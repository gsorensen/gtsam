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
 * Output:
 *   - the mean NEES over the runs, for the full 15-d residual (expected 15)
 *     and for the theta, nu, rho (expected 3 each) and bias (expected 6)
 *     blocks, with the 95 % band of the mean 15-d NEES, chi2(15 M) / M,
 *   - test 1: the mean covariance P of each configuration against Van Loan
 *     (largest relative sigma difference per block, largest correlation
 *     difference, relative Frobenius norm),
 *   - for each block and reference: predicted sigma (from the mean P), sample
 *     std, RMSE (includes the mean error) and std / sigma,
 *   - test 2: for each block pair, the largest predicted |correlation| and
 *     the largest |sample - predicted| correlation (sampling std about
 *     1/sqrt(M)).
 *
 * Usage: FactorMonteCarlo [--rate Hz] [--T s] [--wscale rad/s]
 *            [--grade fog|mems|consumer] [--noise-scale s] [--runs M]
 *            [--sub n] [--seed n] [--threads n]
 */

#include <gtsam/navigation/CombinedImuFactor2.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <array>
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

// Correlation matrix of a covariance matrix.
Matrix corr(const Matrix& C) {
  const Vector d = C.diagonal().cwiseSqrt().cwiseInverse();
  return d.asDiagonal() * C * d.asDiagonal();
}

// Blocks of the 15-d residual and the block pairs of the correlation test.
const int kStart[5] = {0, 3, 6, 9, 12};
const char* kBlock[5] = {"theta", "nu", "rho", "b_acc", "b_gyro"};
struct Pair {
  const char* name;
  int r0, nr, c0, nc;
};
const Pair kPairs[5] = {{"theta-nu", 0, 3, 3, 3}, {"theta-rho", 0, 3, 6, 3},
                        {"nu-rho", 3, 3, 6, 3}, {"pose-b_acc", 0, 9, 9, 3},
                        {"pose-b_gyro", 0, 9, 12, 3}};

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
  // Residuals of all runs ([config][truth|clean], runs x 15) and the sum of
  // the factor covariances, for the covariance statistics.
  std::vector<std::array<Matrix, 2>> res(kConfigs.size());
  for (auto& a : res)
    for (auto& m : a) m = Matrix::Zero(o.runs, 15);
  std::vector<Matrix> Ssum(kConfigs.size(), Matrix::Zero(15, 15));
  std::mutex mtx;
  const int nthreads = o.threads > 0 ? o.threads
                       : std::max(1u, std::thread::hardware_concurrency());
  auto worker = [&](int tid) {
    std::vector<Sums> local(kConfigs.size());
    std::vector<Matrix> localS(kConfigs.size(), Matrix::Zero(15, 15));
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
        res[c][0].row(m) = r.transpose();  // each run has its own row
        r.head<9>() = pims[c].computeError(xi, xj_clean[c], CB(), {}, {}, {});
        addNees(r, S, local[c].clean);
        res[c][1].row(m) = r.transpose();
        localS[c] += S;
      }
    }
    std::lock_guard<std::mutex> lock(mtx);
    for (size_t c = 0; c < kConfigs.size(); ++c) Ssum[c] += localS[c];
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

  std::vector<Matrix> P(kConfigs.size());
  for (size_t c = 0; c < kConfigs.size(); ++c) P[c] = Ssum[c] / M;
  const Matrix& PV = P.back();  // Van Loan (exact discretisation)
  const Matrix CV = corr(PV);

  std::cout << "## test 1: mean P against Van Loan (max |sigma/sigma_VL - 1| per "
               "block, max |corr - corr_VL|, ||P - P_VL||_F / ||P_VL||_F)\n"
            << "config          ";
  for (const char* b : kBlock) std::cout << std::setw(11) << b;
  std::cout << "       corr   frob\n" << std::scientific << std::setprecision(2);
  for (size_t c = 0; c + 1 < kConfigs.size(); ++c) {
    std::cout << std::left << std::setw(16) << kConfigs[c].name << std::right;
    const Vector q = (P[c].diagonal().array() / PV.diagonal().array()).sqrt() - 1;
    for (int b = 0; b < 5; ++b)
      std::cout << std::setw(11) << q.segment(kStart[b], 3).cwiseAbs().maxCoeff();
    std::cout << std::setw(11) << (corr(P[c]) - CV).cwiseAbs().maxCoeff()
              << std::setw(10) << (P[c] - PV).norm() / PV.norm() << "\n";
  }

  std::cout << "## predicted sigma (mean P), sample std and RMSE, RMS over the 3 "
               "axes of each block\n"
            << "config            ref    block       sigma        std       rmse"
               "  std/sigma\n";
  for (size_t c = 0; c < kConfigs.size(); ++c)
    for (int ref = 0; ref < 2; ++ref) {
      const Matrix& E = res[c][ref];
      const Vector mean = E.colwise().mean();
      const Matrix D = E.rowwise() - mean.transpose();
      const Vector var = D.colwise().squaredNorm() / (M - 1);
      const Vector ms = E.colwise().squaredNorm() / M;
      for (int b = 0; b < 5; ++b) {
        auto rms3 = [&](const Vector& v) {
          return std::sqrt(v.segment(kStart[b], 3).mean());
        };
        const double sig = rms3(P[c].diagonal()), sd = rms3(var);
        std::cout << std::left << std::setw(17) << kConfigs[c].name << " "
                  << std::setw(6) << (ref == 0 ? "truth" : "clean") << " "
                  << std::setw(7) << kBlock[b] << std::right << std::setw(11)
                  << sig << std::setw(11) << sd << std::setw(11) << rms3(ms)
                  << std::fixed << std::setprecision(3) << std::setw(11)
                  << sd / sig << std::scientific << std::setprecision(2) << "\n";
      }
    }

  std::cout << std::fixed << std::setprecision(3)
            << "## test 2: correlations (max |predicted|, max |sample - "
               "predicted|; sampling std ~ "
            << 1 / std::sqrt(M) << ")\nconfig            ref   ";
  for (const auto& pr : kPairs) std::cout << std::setw(14) << pr.name;
  std::cout << "\n";
  for (size_t c = 0; c < kConfigs.size(); ++c)
    for (int ref = 0; ref < 2; ++ref) {
      const Matrix& E = res[c][ref];
      const Matrix D = E.rowwise() - E.colwise().mean();
      const Matrix CS = corr(D.transpose() * D / (M - 1)), CP = corr(P[c]);
      std::cout << std::left << std::setw(17) << kConfigs[c].name << " "
                << std::setw(6) << (ref == 0 ? "truth" : "clean") << std::right;
      for (const auto& pr : kPairs) {
        const Matrix cp = CP.block(pr.r0, pr.c0, pr.nr, pr.nc);
        const Matrix cs = CS.block(pr.r0, pr.c0, pr.nr, pr.nc);
        std::cout << std::setw(7) << cp.cwiseAbs().maxCoeff() << std::setw(7)
                  << (cs - cp).cwiseAbs().maxCoeff();
      }
      std::cout << "\n";
    }
  return 0;
}
