/**
 * @file   DeadReckoningMC.cpp
 * @brief  Monte Carlo dead reckoning on the Sim 1 path: Brossard (simple
 *         increment, first-order Q_d) against Ours (full increment,
 *         fourth-order Q_d) and Van Loan (full increment, exact Q_d).
 *
 * The clean IMU and the truth come from a Sim 1 CSV (coning/sculling data,
 * nu_rot = 0). The dead reckoning starts at the true state at t0 with zero
 * covariance and the true bias (zero). One IMU factor spans [t0, t]. In each
 * run the IMU gets new white noise and a bias random walk with the densities
 * of the filter model (MEMS, as LongRangeFixedLagSmoother with ConstantBias).
 * Each method adds its own nu_rot: f <- f + c/2 dt (w x f), c = 1 for
 * Brossard and c = 0 for Ours. Both methods use the same noise draws.
 *
 * At each output time the 15-d factor residual at the reference states is
 * compared with residualCovariance(). Two references:
 *   truth : the true state from the CSV (increment error and noise),
 *   clean : the noise-free dead reckoning of the same method (noise only).
 * With --bias 0 the IMU has white noise only, the factor uses zero bias
 * noise, and the NEES uses the 9-d pose residual (column nees9).
 *
 * With --trace file, the program also writes the errors in roll, pitch, yaw
 * [rad], NED velocity and NED position against the truth, with the standard
 * deviations mapped from residualCovariance(), for the first --ntrace runs
 * (run 0, 1, ...) and the noise-free run (run "clean"). Rows with run "std"
 * hold the sample mean (error columns) and the sample std (sigma columns)
 * over all runs.
 *
 * Output TSV (one row per time, config and reference): mean NEES of the 15-d
 * residual and of the theta, nu, rho blocks, the RSS sigma of these blocks
 * (square root of the trace of the mean covariance block) and the RMSE (RSS
 * over the 3 axes of the mean squared residual).
 *
 * Usage: DeadReckoningMC --csv file [--t0 s] [--t1 s] [--every s]
 *            [--runs M] [--seed n] [--threads n] [--shift k] [--bias 0|1]
 *            [--out file] [--trace file] [--ntrace n]
 */

#include <gtsam/navigation/CombinedImuFactor2.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using namespace gtsam;
using CB = imuBias::ConstantBias;
using PIM = PreintegratedCombinedMeasurements2T<ManifoldPreintegrationSE23<CB>, CB>;
using Params = PreintegrationCombinedParamsT<CB>;

namespace {

struct Options {
  std::string csv, out = "dr_mc.tsv", trace;
  double t0 = 80, t1 = 660, every = 1;
  int runs = 1000, threads = 0, shift = 0, bias = 1, ntrace = 20;
  unsigned seed = 1;
};

struct Config {
  std::string name;
  SE23IncrementModel inc;
  SE23CovarianceMethod cov;
  double c;  // nu_rot factor
};

const std::vector<Config> kConfigs = {
    {"brossard", SE23IncrementModel::SimpleGlobalAcc,
     SE23CovarianceMethod::Brossard, 1.0},
    {"ours", SE23IncrementModel::ConstantBodyImu, SE23CovarianceMethod::Ours,
     0.0},
    {"vanloan", SE23IncrementModel::ConstantBodyImu,
     SE23CovarianceMethod::VanLoan, 0.0},
};

// MEMS (STIM300 class) densities of LongRangeFixedLagSmoother, ConstantBias.
struct Noise {
  double sv, sq, sba, sbg;
};
Noise memsNoise() {
  const double g0 = 9.81, d2r = M_PI / 180.0, tau = 300.0;
  const double arw = 0.15, vrw = 0.07, bi_acc = 0.05, bi_ars = 0.5;
  const double P_acc = std::pow(bi_acc * g0 / 1000.0, 2);
  const double P_ars = std::pow(bi_ars / 3600.0 * d2r, 2);
  const double k = 1.0 - std::exp(-2.0 / tau);  // t_eval = 1 s
  return {vrw / 60.0, arw / 60.0 * d2r, std::sqrt(P_acc * k),
          std::sqrt(P_ars * k)};
}

std::shared_ptr<Params> makeParams(const Noise& n) {
  auto p = Params::MakeSharedD(9.81);
  p->accelerometerCovariance = n.sv * n.sv * I_3x3;
  p->gyroscopeCovariance = n.sq * n.sq * I_3x3;
  p->integrationCovariance = 1e-10 * I_3x3;
  p->biasAccCovariance = n.sba * n.sba * I_3x3;
  p->biasOmegaCovariance = n.sbg * n.sbg * I_3x3;
  return p;
}

// Accumulators at one output time for one config and reference.
struct Acc {
  double nees[4] = {0, 0, 0, 0};   // all (15-d or 9-d), theta, nu, rho
  double sq[3] = {0, 0, 0};        // sum of squared residual, per block
  double var[3] = {0, 0, 0};       // sum of trace of the covariance block
  void add(const Vector& r, const Matrix& S, int dim) {
    const Vector rd = r.head(dim);
    nees[0] += rd.dot(S.topLeftCorner(dim, dim).ldlt().solve(rd));
    for (int b = 0; b < 3; ++b) {
      const Vector rb = r.segment(3 * b, 3);
      const Matrix Sb = S.block(3 * b, 3 * b, 3, 3);
      nees[1 + b] += rb.dot(Sb.ldlt().solve(rb));
      sq[b] += rb.squaredNorm();
      var[b] += Sb.trace();
    }
  }
  void merge(const Acc& o) {
    for (int i = 0; i < 4; ++i) nees[i] += o.nees[i];
    for (int i = 0; i < 3; ++i) { sq[i] += o.sq[i]; var[i] += o.var[i]; }
  }
};

// Error of an estimate against the truth: roll, pitch, yaw [rad] (wrapped),
// NED velocity and NED position.
Vector9 nedError(const Se23& x, const Se23& xt) {
  Vector3 de = x.rotation().rpy() - xt.rotation().rpy();
  for (int i = 0; i < 3; ++i) de(i) = std::remainder(de(i), 2.0 * M_PI);
  Vector9 e;
  e << de, x.x(0) - xt.x(0), x.x(1) - xt.x(1);
  return e;
}

// Standard deviations of these errors from the residual covariance S, for the
// right perturbation x = xhat Exp([theta, nu, rho]): roll/pitch/yaw rows by
// central differences, velocity and position rows R.
Vector9 nedSigma(const Se23& x, const Matrix& S) {
  const Rot3 R = x.rotation();
  Matrix J = Matrix::Zero(9, 9);
  const double h = 1e-6;
  for (int i = 0; i < 3; ++i) {
    Vector3 d = Vector3::Zero();
    d(i) = h;
    Vector3 de = (R * Rot3::Expmap(d)).rpy() - (R * Rot3::Expmap(-d)).rpy();
    for (int k = 0; k < 3; ++k) de(k) = std::remainder(de(k), 2.0 * M_PI);
    J.block<3, 1>(0, i) = de / (2.0 * h);
  }
  J.block<3, 3>(3, 3) = R.matrix();
  J.block<3, 3>(6, 6) = R.matrix();
  return (J * S.topLeftCorner(9, 9) * J.transpose()).diagonal().cwiseSqrt();
}

// Sample statistics of the NED errors at one output time: sums of e, e^2 and
// (e / sigma)^2.
struct NedAcc {
  Vector9 s1 = Vector9::Zero(), s2 = Vector9::Zero(), z2 = Vector9::Zero();
  void add(const Vector9& e, const Vector9& sig) {
    s1 += e;
    s2 += e.cwiseProduct(e);
    z2 += e.cwiseQuotient(sig).cwiseAbs2();
  }
  void merge(const NedAcc& o) { s1 += o.s1; s2 += o.s2; z2 += o.z2; }
};

std::string row(const std::string& run, double t, const std::string& cfg,
                const Vector9& e, const Vector9& sig) {
  std::ostringstream ss;
  ss << std::setprecision(8) << run << "\t" << t << "\t" << cfg;
  for (int i = 0; i < 9; ++i) ss << "\t" << e(i);
  for (int i = 0; i < 9; ++i) ss << "\t" << sig(i);
  return ss.str() + "\n";
}

bool parse(int argc, char** argv, Options& o) {
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; return false; }
    const std::string v = argv[++i];
    if (a == "--csv") o.csv = v;
    else if (a == "--out") o.out = v;
    else if (a == "--t0") o.t0 = std::stod(v);
    else if (a == "--t1") o.t1 = std::stod(v);
    else if (a == "--every") o.every = std::stod(v);
    else if (a == "--runs") o.runs = std::stoi(v);
    else if (a == "--seed") o.seed = static_cast<unsigned>(std::stoul(v));
    else if (a == "--threads") o.threads = std::stoi(v);
    else if (a == "--shift") o.shift = std::stoi(v);
    else if (a == "--bias") o.bias = std::stoi(v);
    else if (a == "--trace") o.trace = v;
    else if (a == "--ntrace") o.ntrace = std::stoi(v);
    else { std::cerr << "Unknown option " << a << "\n"; return false; }
  }
  if (o.csv.empty()) { std::cerr << "--csv is required\n"; return false; }
  return true;
}

}  // namespace

int main(int argc, char** argv) {
  Options o;
  if (!parse(argc, argv, o)) return 1;

  // CSV row k: truth at t_k = k dt (position 1-3, velocity 4-6, quaternion
  // w,x,y,z 7-10), clean IMU f 11-13 and w 14-16, IMU rate in column 30.
  std::ifstream fin(o.csv);
  std::vector<std::vector<double>> rows;
  for (std::string line; std::getline(fin, line);) {
    std::stringstream ss(line);
    std::vector<double> r;
    for (std::string c; std::getline(ss, c, ',');) r.push_back(std::stod(c));
    rows.push_back(r);
  }
  const double dt = 1.0 / rows[0][30];
  auto state = [&](int k) {
    const auto& r = rows[k];
    return Se23(Rot3::Quaternion(r[7], r[8], r[9], r[10]),
                Vector3(r[4], r[5], r[6]), Point3(r[1], r[2], r[3]));
  };
  const int k0 = static_cast<int>(std::lround(o.t0 / dt));
  const int k1 = std::min<int>(rows.size() - 1, std::lround(o.t1 / dt));
  const int kev = std::max(1, static_cast<int>(std::lround(o.every / dt)));
  // The IMU sample of the step t_k -> t_{k+1} is row k + 1 + shift.
  std::vector<Vector3> fm, wm;
  for (int k = k0; k < k1; ++k) {
    const auto& r = rows[k + 1 + o.shift];
    fm.emplace_back(r[11], r[12], r[13]);
    wm.emplace_back(r[14], r[15], r[16]);
  }
  const int K = k1 - k0, nout = K / kev;
  const Se23 xi = state(k0);
  std::vector<Se23> xtruth;
  for (int j = 1; j <= nout; ++j) xtruth.push_back(state(k0 + j * kev));

  Noise n = memsNoise();
  if (!o.bias) n.sba = n.sbg = 0.0;
  const int dim = o.bias ? 15 : 9;
  const auto p = makeParams(n);
  auto withNuRot = [&](const Vector3& f, const Vector3& w, double c) -> Vector3 {
    return f + 0.5 * c * dt * w.cross(f);
  };

  // Noise-free dead reckoning of each config: reference states, and the
  // largest position and velocity error against the truth.
  const size_t C = kConfigs.size();
  std::vector<std::vector<Se23>> xclean(C);
  std::vector<std::string> trace;  // rows of the trace file
  std::cout << "# clean dead reckoning, " << o.t0 << "-" << o.t1
            << " s, max error against the truth\n";
  for (size_t c = 0; c < C; ++c) {
    PIM pim(p, CB(), Eigen::Matrix<double, 15, 15>::Zero(), kConfigs[c].inc,
            kConfigs[c].cov);
    double ep = 0, ev = 0;
    for (int k = 0; k < K; ++k) {
      pim.integrateMeasurement(withNuRot(fm[k], wm[k], kConfigs[c].c), wm[k], dt);
      if ((k + 1) % kev == 0) {
        const Se23 x = pim.predict(xi, CB());
        const Se23& xt = xtruth[(k + 1) / kev - 1];
        ep = std::max(ep, (x.x(1) - xt.x(1)).norm());
        ev = std::max(ev, (x.x(0) - xt.x(0)).norm());
        xclean[c].push_back(x);
        trace.push_back(row("clean", o.t0 + (k + 1) * dt, kConfigs[c].name,
                            nedError(x, xt),
                            nedSigma(x, pim.residualCovariance())));
      }
    }
    std::cout << "#   " << kConfigs[c].name << ": position " << ep
              << " m, velocity " << ev << " m/s\n";
  }

  // [config][ref][output time]
  std::vector<std::vector<std::vector<Acc>>> acc(
      C, std::vector<std::vector<Acc>>(2, std::vector<Acc>(nout)));
  std::vector<std::vector<NedAcc>> ned(C, std::vector<NedAcc>(nout));
  std::mutex mtx;
  const int nthreads = o.threads > 0 ? o.threads
                       : std::max(1u, std::thread::hardware_concurrency());
  auto worker = [&](int tid) {
    auto local = acc;
    auto localNed = ned;
    std::vector<std::string> localTrace;
    for (int m = tid; m < o.runs; m += nthreads) {
      std::mt19937 gen(o.seed * 100003u + m);
      std::normal_distribution<double> nd;
      auto rn = [&]() { return Vector3(nd(gen), nd(gen), nd(gen)); };
      std::vector<PIM> pims;
      for (const auto& cf : kConfigs)
        pims.emplace_back(p, CB(), Eigen::Matrix<double, 15, 15>::Zero(),
                          cf.inc, cf.cov);
      Vector3 ba = Vector3::Zero(), bg = Vector3::Zero();
      for (int k = 0; k < K; ++k) {
        const Vector3 f = fm[k] + ba + n.sv / std::sqrt(dt) * rn();
        const Vector3 w = wm[k] + bg + n.sq / std::sqrt(dt) * rn();
        for (size_t c = 0; c < C; ++c)
          pims[c].integrateMeasurement(withNuRot(f, w, kConfigs[c].c), w, dt);
        ba += n.sba * std::sqrt(dt) * rn();
        bg += n.sbg * std::sqrt(dt) * rn();
        if ((k + 1) % kev != 0) continue;
        const int j = (k + 1) / kev - 1;
        for (size_t c = 0; c < C; ++c) {
          const Matrix S = pims[c].residualCovariance();
          Vector r(15);
          r << pims[c].computeError(xi, xtruth[j], CB(), {}, {}, {}), ba, bg;
          local[c][0][j].add(r, S, dim);
          r.head<9>() = pims[c].computeError(xi, xclean[c][j], CB(), {}, {}, {});
          local[c][1][j].add(r, S, dim);
          const Se23 x = pims[c].predict(xi, CB());
          const Vector9 e = nedError(x, xtruth[j]), sig = nedSigma(x, S);
          localNed[c][j].add(e, sig);
          if (m < o.ntrace)
            localTrace.push_back(row(std::to_string(m), o.t0 + (k + 1) * dt,
                                     kConfigs[c].name, e, sig));
        }
      }
    }
    std::lock_guard<std::mutex> lock(mtx);
    for (size_t c = 0; c < C; ++c)
      for (int ref = 0; ref < 2; ++ref)
        for (int j = 0; j < nout; ++j) acc[c][ref][j].merge(local[c][ref][j]);
    for (size_t c = 0; c < C; ++c)
      for (int j = 0; j < nout; ++j) ned[c][j].merge(localNed[c][j]);
    trace.insert(trace.end(), localTrace.begin(), localTrace.end());
  };
  std::vector<std::thread> pool;
  for (int t = 0; t < nthreads; ++t) pool.emplace_back(worker, t);
  for (auto& th : pool) th.join();

  const double M = o.runs;
  std::ofstream out(o.out);
  out << "t\tconfig\tref\tnees" << dim << "\tnees_theta\tnees_nu\tnees_rho\tsig_theta\t"
         "sig_nu\tsig_rho\trmse_theta\trmse_nu\trmse_rho\n"
      << std::setprecision(8);
  for (int j = 0; j < nout; ++j)
    for (size_t c = 0; c < C; ++c)
      for (int ref = 0; ref < 2; ++ref) {
        const Acc& a = acc[c][ref][j];
        out << o.t0 + (j + 1) * kev * dt << "\t" << kConfigs[c].name << "\t"
            << (ref == 0 ? "truth" : "clean");
        for (int i = 0; i < 4; ++i) out << "\t" << a.nees[i] / M;
        for (int b = 0; b < 3; ++b) out << "\t" << std::sqrt(a.var[b] / M);
        for (int b = 0; b < 3; ++b) out << "\t" << std::sqrt(a.sq[b] / M);
        out << "\n";
      }
  std::cout << "# runs " << o.runs << ", output " << o.out << "\n";

  // Per-axis check: time mean of the mean (e / sigma)^2, expected 1.
  std::cout << "# mean (e/sigma)^2 per axis: roll pitch yaw vN vE vD pN pE pD\n";
  for (size_t c = 0; c < C; ++c) {
    Vector9 z = Vector9::Zero();
    for (int j = 0; j < nout; ++j) z += ned[c][j].z2 / (M * nout);
    std::cout << "#   " << kConfigs[c].name << std::fixed
              << std::setprecision(3);
    for (int i = 0; i < 9; ++i) std::cout << " " << z(i);
    std::cout << "\n" << std::defaultfloat;
  }
  if (!o.trace.empty()) {
    std::ofstream tr(o.trace);
    tr << "run\tt\tconfig";
    for (const char* a : {"roll", "pitch", "yaw", "vn", "ve", "vd", "pn", "pe", "pd"})
      tr << "\te_" << a;
    for (const char* a : {"roll", "pitch", "yaw", "vn", "ve", "vd", "pn", "pe", "pd"})
      tr << "\ts_" << a;
    tr << "\n";
    for (const auto& l : trace) tr << l;
    for (size_t c = 0; c < C; ++c)
      for (int j = 0; j < nout; ++j) {
        const Vector9 mean = ned[c][j].s1 / M;
        const Vector9 var = (ned[c][j].s2 - M * mean.cwiseAbs2()) / (M - 1);
        tr << row("std", o.t0 + (j + 1) * kev * dt, kConfigs[c].name, mean,
                  var.cwiseSqrt());
      }
    std::cout << "# trace " << o.trace << "\n";
  }
  return 0;
}
