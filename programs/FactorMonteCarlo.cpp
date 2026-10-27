/**
 * @file   FactorMonteCarlo.cpp
 * @brief  Monte Carlo test of the SE_2(3) IMU-factor uncertainty, without a
 *         smoother.
 *
 * One CombinedImuFactor2 (ConstantBias) over T seconds. In each Monte Carlo
 * run the IMU gets fresh white noise and a bias random walk (b_i = 0 known).
 * The residual of the factor at the true states is compared with the factor
 * covariance (residualCovariance) of each configuration:
 *
 *   brossard-simple : Brossard covariance + simple (global-acc) increment
 *   brossard-full   : Brossard covariance + full (body-IMU) increment
 *   ours-full       : Ours (4th-order series) + full increment
 *   vanloan-full    : Van Loan (exact) + full increment
 *
 * Two references for the state at t_j:
 *   truth : the true motion, integrated at SUB sub-steps for each IMU sample;
 *           the IMU sample is the mean rate and specific force over its
 *           interval (increment-type IMU), so no increment model is exact,
 *   clean : the noise-free preintegration of the same configuration, so only
 *           the noise propagation is tested.
 *
 * Output: the mean NEES over the runs, for the full 15-d residual (expected
 * 15) and for the theta, nu, rho (expected 3 each) and bias (expected 6)
 * blocks, with the 95 % band of the mean 15-d NEES, chi2(15 M) / M.
 *
 * Usage: FactorMonteCarlo [--rate Hz] [--T s] [--wscale rad/s]
 *            [--grade fog|mems|consumer] [--noise-scale s] [--runs M]
 *            [--sub n] [--seed n] [--threads n]
 */

#include <gtsam/navigation/CombinedImuFactor2.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <random>
#include <string>
#include <thread>
#include <vector>

using namespace gtsam;
using CB = imuBias::ConstantBias;
using PIM = PreintegratedCombinedMeasurements2T<ManifoldPreintegrationSE23<CB>, CB>;
using Params = PreintegrationCombinedParamsT<CB>;

namespace {

struct Options {
  double rate = 100, T = 60, wscale = 0.1, noise_scale = 1;
  std::string grade = "mems";
  int runs = 500, sub = 20, threads = 0;
  unsigned seed = 1;
};

struct Config {
  std::string name;
  SE23IncrementModel inc;
  SE23CovarianceMethod cov;
};

const std::vector<Config> kConfigs = {
    {"brossard-simple", SE23IncrementModel::SimpleGlobalAcc,
     SE23CovarianceMethod::Brossard},
    {"brossard-full", SE23IncrementModel::ConstantBodyImu,
     SE23CovarianceMethod::Brossard},
    {"ours-full", SE23IncrementModel::ConstantBodyImu, SE23CovarianceMethod::Ours},
    {"vanloan-full", SE23IncrementModel::ConstantBodyImu,
     SE23CovarianceMethod::VanLoan},
};

// True body rate [rad/s] and specific force [m/s^2] at time t.
Vector3 trueOmega(double t, double w) {
  return w * Vector3(0.6 * std::sin(1.3 * t), 0.5 * std::cos(0.9 * t),
                     0.4 + 0.3 * std::sin(0.5 * t));
}
Vector3 trueForce(double t) {
  return Vector3(1.0 * std::sin(0.3 * t), 0.5 * std::cos(0.7 * t), -9.81);
}

// IMU noise densities of LongRangeFixedLagSmoother: white noise sigma
// [unit/sqrt(s)] and bias random-walk sigma (GM driving PSD 2 P_inf / tau).
struct Noise {
  double sv, sq, sba, sbg;
};
Noise gradeNoise(const std::string& g, double scale) {
  const double g0 = 9.81, d2r = M_PI / 180.0, tau = 300.0;
  double arw, vrw, bi_acc, bi_ars;
  if (g == "fog") {
    arw = 0.005; vrw = 30e-6 * g0 * 60.0; bi_acc = 0.100; bi_ars = 0.05;
  } else if (g == "consumer") {
    arw = 0.5; vrw = 0.1; bi_acc = 0.5; bi_ars = 100.0;
  } else {  // mems (STIM300 class)
    arw = 0.15; vrw = 0.07; bi_acc = 0.05; bi_ars = 0.5;
  }
  const double s_acc = bi_acc * g0 / 1000.0, s_ars = bi_ars / 3600.0 * d2r;
  return {scale * vrw / 60.0, scale * arw / 60.0 * d2r,
          scale * std::sqrt(2.0 / tau) * s_acc, scale * std::sqrt(2.0 / tau) * s_ars};
}

std::shared_ptr<Params> makeParams(const Noise& n) {
  auto p = Params::MakeSharedD(9.81);
  p->accelerometerCovariance = n.sv * n.sv * I_3x3;
  p->gyroscopeCovariance = n.sq * n.sq * I_3x3;
  p->integrationCovariance = 1e-12 * I_3x3;
  p->biasAccCovariance = n.sba * n.sba * I_3x3;
  p->biasOmegaCovariance = n.sbg * n.sbg * I_3x3;
  return p;
}

// Mean NEES sums for one configuration: [full, theta, nu, rho, bias].
struct Sums {
  double truth[5] = {0, 0, 0, 0, 0}, clean[5] = {0, 0, 0, 0, 0};
};

void addNees(const Vector& r, const Matrix& S, double* acc) {
  acc[0] += r.dot(S.ldlt().solve(r));
  const int start[4] = {0, 3, 6, 9}, size[4] = {3, 3, 3, 6};
  for (int b = 0; b < 4; ++b) {
    const Vector rb = r.segment(start[b], size[b]);
    const Matrix Sb = S.block(start[b], start[b], size[b], size[b]);
    acc[1 + b] += rb.dot(Sb.ldlt().solve(rb));
  }
}

bool parse(int argc, char** argv, Options& o) {
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; return false; }
    const std::string v = argv[++i];
    if (a == "--rate") o.rate = std::stod(v);
    else if (a == "--T") o.T = std::stod(v);
    else if (a == "--wscale") o.wscale = std::stod(v);
    else if (a == "--noise-scale") o.noise_scale = std::stod(v);
    else if (a == "--grade") o.grade = v;
    else if (a == "--runs") o.runs = std::stoi(v);
    else if (a == "--sub") o.sub = std::stoi(v);
    else if (a == "--seed") o.seed = static_cast<unsigned>(std::stoul(v));
    else if (a == "--threads") o.threads = std::stoi(v);
    else { std::cerr << "Unknown option " << a << "\n"; return false; }
  }
  return true;
}

}  // namespace

int main(int argc, char** argv) {
  Options o;
  if (!parse(argc, argv, o)) return 1;
  const double dt = 1.0 / o.rate, ds = dt / o.sub;
  const int K = static_cast<int>(std::lround(o.T * o.rate));
  const Noise n = gradeNoise(o.grade, o.noise_scale);
  const auto p = makeParams(n);
  const Se23 xi(Rot3::Ypr(0.3, 0.02, -0.01), Vector3(60, 0, 0),
                Point3(0, 0, -1000));

  // Mean IMU samples over each interval (from midpoint sub-samples) and the
  // true state at t_j (sub-step integration with the full increment).
  std::vector<Vector3> fm(K), wm(K);
  PIM truth(p, CB(), Eigen::Matrix<double, 15, 15>::Zero(),
            SE23IncrementModel::ConstantBodyImu, SE23CovarianceMethod::Ours);
  for (int k = 0; k < K; ++k) {
    Vector3 fs = Vector3::Zero(), ws = Vector3::Zero();
    for (int s = 0; s < o.sub; ++s) {
      const double t = k * dt + (s + 0.5) * ds;
      const Vector3 f = trueForce(t), w = trueOmega(t, o.wscale);
      truth.integrateMeasurement(f, w, ds);
      fs += f; ws += w;
    }
    fm[k] = fs / o.sub; wm[k] = ws / o.sub;
  }
  const Se23 xj_truth = truth.predict(xi, CB());

  // Noise-free reference of each configuration.
  std::vector<Se23> xj_clean;
  for (const auto& c : kConfigs) {
    PIM pim(p, CB(), Eigen::Matrix<double, 15, 15>::Zero(), c.inc, c.cov);
    for (int k = 0; k < K; ++k) pim.integrateMeasurement(fm[k], wm[k], dt);
    xj_clean.push_back(pim.predict(xi, CB()));
  }

  std::vector<Sums> sums(kConfigs.size());
  std::mutex mtx;
  const int nthreads = o.threads > 0 ? o.threads
                       : std::max(1u, std::thread::hardware_concurrency());
  auto worker = [&](int tid) {
    std::vector<Sums> local(kConfigs.size());
    for (int m = tid; m < o.runs; m += nthreads) {
      std::mt19937 gen(o.seed * 100003u + m);
      std::normal_distribution<double> nd;
      auto rn = [&]() { return Vector3(nd(gen), nd(gen), nd(gen)); };
      std::vector<PIM> pims;
      for (const auto& c : kConfigs)
        pims.emplace_back(p, CB(), Eigen::Matrix<double, 15, 15>::Zero(), c.inc,
                          c.cov);
      Vector3 ba = Vector3::Zero(), bg = Vector3::Zero();
      for (int k = 0; k < K; ++k) {
        const Vector3 f = fm[k] + ba + n.sv / std::sqrt(dt) * rn();
        const Vector3 w = wm[k] + bg + n.sq / std::sqrt(dt) * rn();
        for (auto& pim : pims) pim.integrateMeasurement(f, w, dt);
        ba += n.sba * std::sqrt(dt) * rn();
        bg += n.sbg * std::sqrt(dt) * rn();
      }
      Vector6 rb;
      rb << ba, bg;  // bias residual b_j - b_i, b_i = 0
      for (size_t c = 0; c < kConfigs.size(); ++c) {
        const Matrix S = pims[c].residualCovariance();
        Vector r(15);
        r << pims[c].computeError(xi, xj_truth, CB(), {}, {}, {}), rb;
        addNees(r, S, local[c].truth);
        r.head<9>() = pims[c].computeError(xi, xj_clean[c], CB(), {}, {}, {});
        addNees(r, S, local[c].clean);
      }
    }
    std::lock_guard<std::mutex> lock(mtx);
    for (size_t c = 0; c < kConfigs.size(); ++c)
      for (int i = 0; i < 5; ++i) {
        sums[c].truth[i] += local[c].truth[i];
        sums[c].clean[i] += local[c].clean[i];
      }
  };
  std::vector<std::thread> pool;
  for (int t = 0; t < nthreads; ++t) pool.emplace_back(worker, t);
  for (auto& th : pool) th.join();

  // 95 % band of the mean 15-d NEES (Wilson-Hilferty approximation of chi2).
  auto chi2q = [](double k, double z) {
    const double a = 2.0 / (9.0 * k);
    return k * std::pow(1.0 - a + z * std::sqrt(a), 3);
  };
  const double M = o.runs;
  std::cout << std::fixed << std::setprecision(3) << "# rate " << o.rate
            << " Hz, T " << o.T << " s, wscale " << o.wscale << " rad/s, grade "
            << o.grade << ", noise-scale " << o.noise_scale << ", runs "
            << o.runs << "; band of mean NEES15 [" << chi2q(15 * M, -1.96) / M
            << ", " << chi2q(15 * M, 1.96) / M << "]\n";
  std::cout << "config            ref     NEES15  theta     nu    rho   bias\n";
  for (size_t c = 0; c < kConfigs.size(); ++c)
    for (int ref = 0; ref < 2; ++ref) {
      const double* s = ref == 0 ? sums[c].truth : sums[c].clean;
      std::cout << std::left << std::setw(17) << kConfigs[c].name << " "
                << std::setw(6) << (ref == 0 ? "truth" : "clean") << std::right;
      for (int i = 0; i < 5; ++i) std::cout << std::setw(7) << s[i] / M;
      std::cout << "\n";
    }
  return 0;
}
