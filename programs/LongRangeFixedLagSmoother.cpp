/**
 * @file LongRangeFixedLagSmoother.cpp
 * @brief Fixed-lag smoother for the long-range INS/GNSS simulation.
 *
 * Copy of SimulationFixedLagSmoother for the data from
 * parnav_ins_simulator/ins_mekf/run_longrange_simulation.m: a 48 min flight
 * with GNSS (default) or RTK at 1 Hz and outages of 60/120/300/600 s (GNSS =
 * NaN in the CSV). A keyframe (with a GPS factor) is added only at an aiding
 * measurement; the preintegration continues over an outage, so one IMU factor
 * spans it. In an outage the output is the preintegrated prediction. The IMU
 * grade (--imu fog|rlg|mems) sets the noise and the GM bias parameters, the
 * same as in the generator. Templated on:
 *   - BIAS:      imuBias::ConstantBias | imuBias::GaussMarkovBias
 *   - UseSE23:   false -> legacy NavState-based CombinedImuFactor on
 *                         (Pose3, Vector3, BIAS)
 *                true  -> SE_2(3) CombinedImuFactor2 on (ExtendedPose3, BIAS)
 *
 * Output CSVs get an `_se23` suffix when UseSE23 is true.
 *
 * --frame ecef reads the data of run_longrange_ecef_simulation.m (ECEF,
 * rotating WGS-84 Earth). The preintegration then uses the rotating-frame
 * prediction (omegaCoriolis = Earth rate) and the gravitation along the
 * nominal path predicted from the last keyframe (setGravityAlongPath), with
 * its first-order coupling to the keyframe state through the gravity
 * gradient, so one IMU factor can span a long outage. The logged errors and 3-sigma
 * bounds are in the local NED frame at the true position.
 */

#include <gtsam/base/Matrix.h>
#include <gtsam/base/Vector.h>
#include <gtsam/geometry/ExtendedPose3.h>
#include <gtsam/geometry/Pose3.h>
#include <gtsam/geometry/Rot3.h>
#include <gtsam/inference/Symbol.h>
#include <gtsam/linear/NoiseModel.h>
#include <gtsam/navigation/CombinedImuFactor.h>
#include <gtsam/navigation/CombinedImuFactor2.h>
#include <gtsam/navigation/CombinedImuFactorGM.h>
#include <gtsam/navigation/GPSFactor.h>
#include <gtsam/navigation/ImuBias.h>
#include <gtsam/navigation/ManifoldPreintegrationSE23.h>
#include <gtsam/navigation/NavState.h>
#include <gtsam/nonlinear/ISAM2.h>
#include <gtsam/nonlinear/IncrementalFixedLagSmoother.h>
#include <gtsam/nonlinear/Marginals.h>
#include <gtsam/nonlinear/NonlinearFactor.h>
#include <gtsam/nonlinear/NonlinearFactorGraph.h>
#include <gtsam/nonlinear/Values.h>

#include <Eigen/Core>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

#include "CovarianceFrames.hpp"
#include "utils.hpp"

using parnav::deg2rad;
using parnav::rad2deg;
using parnav::ssa;

using gtsam::symbol_shorthand::B;
using gtsam::symbol_shorthand::V;
using gtsam::symbol_shorthand::X;

// ============================================================================
// Configuration
// ============================================================================

/// Bias correlation times [s]. For GM these set the mean-reversion; for the
/// Wiener (ConstantBias) branch they set the horizon over which the random-walk
/// PSD is matched to the GM variance. Single source of truth for both.
/// Same as T_acc / T_ars in run_longrange_simulation.m.
constexpr double tau_acc = 300;
constexpr double tau_gyro = 300;

/// Smoother lag [s]
constexpr double default_smoother_lag = 5.0;

/// Aiding scheme
enum class Aiding { GNSS, None };

/// IMU grade (same values as run_longrange_simulation.m)
enum class ImuGrade { FOG, RLG, MEMS, CONSUMER };

/// Position noise (1 sigma) [m] of the aiding sources, the same as in the
/// generator; defaults of --gnss-sigma for --aiding-source rtk|gnss.
constexpr double sigma_rtk_h = 0.02;
constexpr double sigma_rtk_v = 0.04;
constexpr double sigma_gnss_h = 1.5;
constexpr double sigma_gnss_v = 3.0;

/// Default input/output paths (overridable via --data-dir / --input /
/// --output-dir)
const std::string default_data_dir =
    "/Users/ghms/ws/ntnu/parnav_ins_simulator/data/";
const std::string default_output_dir =
    "/Users/ghms/ws/ntnu/parnav_ins_simulator/results/";

inline const char* grade_name(ImuGrade g) {
  return g == ImuGrade::FOG ? "fog" : g == ImuGrade::RLG ? "rlg"
       : g == ImuGrade::MEMS ? "mems" : "consumer";
}

/// Case tag <grade>_<nom|obs>[_gnss][_ecef], used in the input and output
/// file names (no suffix for RTK, the original data sets).
inline std::string case_tag(ImuGrade grade, bool observable, bool rtk,
                            bool ecef) {
  return std::string(grade_name(grade)) + (observable ? "_obs" : "_nom") +
         (rtk ? "" : "_gnss") + (ecef ? "_ecef" : "");
}

// ============================================================================
// WGS-84 Earth model for --frame ecef (same as run_longrange_ecef_simulation.m)
// ============================================================================

namespace ecef {

/// Earth rate in ECEF [rad/s].
const gtsam::Vector3 omega_ie(0.0, 0.0, 7.292115e-5);

constexpr double a = 6378137.0;
constexpr double f = 1.0 / 298.257223563;
constexpr double e2 = f * (2.0 - f);
constexpr double GM = 3.986004418e14;
constexpr double J2 = 1.08263e-3;

/// Rotation from the local NED frame at r to ECEF.
inline gtsam::Rot3 nedToEcef(const gtsam::Point3& r) {
  const double lon = std::atan2(r.y(), r.x());
  const double rho = std::hypot(r.x(), r.y());
  double lat = std::atan2(r.z(), rho * (1.0 - e2));
  for (int i = 0; i < 5; ++i) {
    const double N = a / std::sqrt(1.0 - e2 * std::sin(lat) * std::sin(lat));
    const double h = rho / std::cos(lat) - N;
    lat = std::atan2(r.z(), rho * (1.0 - e2 * N / (N + h)));
  }
  const double sl = std::sin(lat), cl = std::cos(lat);
  const double so = std::sin(lon), co = std::cos(lon);
  gtsam::Matrix3 C;
  C << -sl * co, -so, -cl * co,  //
      -sl * so, co, -cl * so,    //
      cl, 0.0, -sl;
  return gtsam::Rot3(C);
}

/// Gravitation (GM and J2) in ECEF [m/s^2], without the centrifugal term:
/// the rotating-frame prediction adds it.
inline gtsam::Vector3 gravitation(const gtsam::Point3& r) {
  const double rn = r.norm();
  const double z2 = (r.z() / rn) * (r.z() / rn);
  const double k = 1.5 * J2 * (a / rn) * (a / rn);
  return -GM / (rn * rn * rn) *
         gtsam::Vector3(r.x() * (1.0 + k * (1.0 - 5.0 * z2)),
                        r.y() * (1.0 + k * (1.0 - 5.0 * z2)),
                        r.z() * (1.0 + k * (3.0 - 5.0 * z2)));
}

/// Gravity gradient d(gravitation)/dr [1/s^2], by central differences with a
/// 1 m step (truncation ~ g/R^3 * 1 m^2, rounding ~ 1e-15 1/s^2).
inline gtsam::Matrix3 gravitationGradient(const gtsam::Point3& r) {
  gtsam::Matrix3 G;
  for (int i = 0; i < 3; ++i) {
    const gtsam::Vector3 e = gtsam::Vector3::Unit(i);
    G.col(i) = 0.5 * (gravitation(r + e) - gravitation(r - e));
  }
  return G;
}

}  // namespace ecef

/// Build the long-range input CSV name. Mirrors run_longrange_simulation.m:
/// longrange_<grade>_<nom|obs>[_gnss]_<run>_100Hz[_noisy][_biased]_aided_at_<hz>Hz_cpp.csv
/// (obs = manoeuvre_mode 'observable').
inline std::string build_input_file(const std::string& data_dir,
                                    ImuGrade grade, bool observable, bool rtk,
                                    bool ecef, bool with_noise, bool with_bias,
                                    int aiding_hz, int run) {
  char run_str[8];
  snprintf(run_str, sizeof(run_str), "%02d", run);
  std::string f = data_dir + "longrange_" +
                  case_tag(grade, observable, rtk, ecef) +
                  "_" + run_str + "_100Hz";
  if (with_noise) f += "_noisy";
  if (with_bias) f += "_biased";
  f += "_aided_at_" + std::to_string(aiding_hz) + "Hz_cpp.csv";
  return f;
}

/// Runtime options populated from CLI.
struct Options {
  bool use_gauss_markov = true;
  bool use_se23 = true;
  bool use_stock = false;  // --preint gtsam: unmodified GTSAM 4.3 classes
  Aiding aiding_scheme = Aiding::GNSS;
  ImuGrade imu_grade = ImuGrade::FOG;
  bool observable = false;  // --profile observable: the *_obs data set
  std::string data_dir = default_data_dir;
  bool with_noise = true;  // select the _noisy input variant
  bool with_bias = true;   // select the _biased input variant
  int aiding_hz = 1;       // aiding rate [Hz] baked into the input filename
  int run = 1;             // Monte Carlo run index in the input filename
  std::string input_file;  // empty -> built from with_noise/with_bias/aiding_hz
  std::string output_dir = default_output_dir;
  std::string output_suffix;  // Appended before `.csv` in the output filename.
  double duration = 0.0;      // Run-length cap in seconds; 0 = run to end.
  bool init_from_truth = false;  // When true, initialise state from truth
                                 // (auto-enabled for Aiding::None).

  // SE_2(3)-only knobs (ignored for --preint legacy). Default = Our-full
  // (4th-order series covariance + piecewise constant-body-IMU increment).
  gtsam::SE23CovarianceMethod cov_method = gtsam::SE23CovarianceMethod::Ours;
  gtsam::SE23IncrementModel increment =
      gtsam::SE23IncrementModel::ConstantBodyImu;
  // Legacy (SE3/NavState) increment: false = piecewise constant-body-IMU
  // (default, matches SE_2(3); DR reconstructs to 0 on *_exact), true = GTSAM's
  // native NavState::update (global-acc). Ignored for --preint se23.
  bool legacy_use_gtsam_increment = false;
  // --nu-rot <c>: velocity rotation compensation of the IMU data,
  // f <- f + c/2 dt (w x f), i.e. nu_rot = c/2 alpha x nu (Savage). The data
  // has nu_rot = 0, which is correct for the full increment (c = 0); an
  // increment rotated with the start-of-step R only needs c = 1.
  double nu_rot = 0.0;
  bool rtk = false;  // --aiding-source rtk|gnss (default gnss)
  // --init-att-sigma r,p,y [deg]: draw the initial errors from the prior.
  // The start attitude is R_true * Exp(delta), delta ~ N(0, diag(sigma^2)),
  // and the start position/velocity get N(0, A_pos^2/A_vel^2) errors (CSV
  // sigmas); seed from --run. The prior uses the same sigmas. Off by default.
  gtsam::Vector3 init_att_sigma_deg = gtsam::Vector3::Zero();
  // --print-init: print the drawn initial errors (body attitude [rad], position
  // and velocity [m, m/s]) on one INIT_ERR line, then stop. For the ESKF.
  bool print_init = false;
  double gnss_sigma_h = -1.0, gnss_sigma_v = -1.0;  // --gnss-sigma; <0: default
  std::string tag;        // --tag: replaces <grade>_<nom|obs> in output names
  bool full_cov = false;  // --full-cov: append the full 3x3 covariances
  double smoother_lag = default_smoother_lag;  // --lag [s]
  bool ecef = false;  // --frame ecef: ECEF data, rotating-Earth model
  // --outage-keyframes: a keyframe (without a GPS factor) at each aiding
  // epoch in an outage, so no IMU factor spans an outage. Off by default.
  bool outage_keyframes = false;
};

// ============================================================================
// Minimal CSV parsing
// ============================================================================

struct SimulationData {
  uint64_t N;
  Eigen::MatrixXd data;

  // Simulation parameters
  auto freq() const -> uint16_t { return static_cast<uint16_t>(data(0, 30)); }
  auto aiding_freq() const -> uint16_t {
    return static_cast<uint16_t>(data(0, 31));
  }
  auto num_locators() const -> uint16_t {
    return static_cast<uint16_t>(data(0, 53));
  }
  auto time() const -> Eigen::VectorXd { return data.col(23); }

  // True state
  auto true_pos() const -> Eigen::MatrixXd {
    return data.block(0, 1, N, 3).transpose();
  }
  auto true_vel() const -> Eigen::MatrixXd {
    return data.block(0, 4, N, 3).transpose();
  }
  auto true_att() const -> Eigen::MatrixXd {
    return data.block(0, 7, N, 4).transpose();
  }
  auto true_acc_bias() const -> Eigen::MatrixXd {
    return data.block(0, 17, N, 3).transpose();
  }
  auto true_gyro_bias() const -> Eigen::MatrixXd {
    return data.block(0, 20, N, 3).transpose();
  }

  // IMU measurements (specific force and angular rate)
  auto imu_f() const -> Eigen::MatrixXd { return data.block(0, 11, N, 3); }
  auto imu_w() const -> Eigen::MatrixXd { return data.block(0, 14, N, 3); }

  // GNSS measurements
  auto gnss_pos() const -> Eigen::MatrixXd {
    return data.block(0, 24, N, 3).transpose();
  }

  // Initial state estimates
  auto init_pos() const -> Eigen::Vector3d {
    return data.block(0, 33, 1, 3).transpose();
  }
  auto init_vel() const -> Eigen::Vector3d {
    return data.block(0, 37, 1, 3).transpose();
  }
  auto init_att() const -> Eigen::Vector4d {
    return data.block(0, 41, 1, 4).transpose();
  }
  auto init_acc_bias() const -> Eigen::Vector3d {
    return data.block(0, 46, 1, 3).transpose();
  }
  auto init_gyro_bias() const -> Eigen::Vector3d {
    return data.block(0, 50, 1, 3).transpose();
  }

  // Initial state uncertainties (1-sigma)
  auto A_pos() const -> double { return data(0, 32); }
  auto A_vel() const -> double { return data(0, 36); }
  auto A_att() const -> double { return data(0, 40); }
  auto A_acc_bias() const -> double { return data(0, 45); }
  auto A_gyro_bias() const -> double { return data(0, 49); }

};

auto read_simulation_csv(const std::string& filename)
    -> std::optional<SimulationData> {
  std::ifstream file(filename);
  if (!file) {
    std::cerr << "Error: Could not open file " << filename << "\n";
    return std::nullopt;
  }

  std::string line;
  std::vector<double> values;
  int rows = 0;
  while (std::getline(file, line)) {
    std::stringstream ss(line);
    std::string cell;
    while (std::getline(ss, cell, ',')) {
      values.push_back(std::stod(cell));
    }
    ++rows;
  }

  SimulationData sd;
  sd.N = rows;
  sd.data = Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic,
                                           Eigen::Dynamic, Eigen::RowMajor>>(
      values.data(), rows, values.size() / rows);
  return sd;
}

// ============================================================================
// GPS factor on ExtendedPose3
// ============================================================================

/// Minimal position-only measurement factor on ExtendedPose3.
/// Residual = position(X) - measured, so the 3x9 Jacobian picks the rho block.
class GPSFactorSE23 : public gtsam::NoiseModelFactorN<gtsam::Se23> {
  gtsam::Point3 measured_;

 public:
  GPSFactorSE23(gtsam::Key key, const gtsam::Point3& measured,
                const gtsam::SharedNoiseModel& model)
      : gtsam::NoiseModelFactorN<gtsam::Se23>(model, key),
        measured_(measured) {}

  gtsam::Vector evaluateError(const gtsam::Se23& X,
                              gtsam::OptionalMatrixType H) const override {
    if (H) {
      gtsam::Matrix H_p(3, 9);
      gtsam::Point3 p = X.x(1, H_p);
      *H = H_p;
      return p - measured_;
    }
    return X.x(1) - measured_;
  }
};

// ============================================================================
// Main estimation loop — templated on bias + preintegrator family
// ============================================================================

// Stock: the unmodified GTSAM 4.3 PreintegratedCombinedMeasurements and
// CombinedImuFactor (ConstantBias, NED only) instead of the fork's legacy
// sibling.
template <class BIAS, bool UseSE23, bool Stock = false>
void run_estimation(const SimulationData& sd, const Options& opts) {
  // -- Select preintegrator / factor family --
  using PIMLegacy = std::conditional_t<
      Stock, gtsam::PreintegratedCombinedMeasurements,
      gtsam::PreintegratedCombinedMeasurementsGMT<
          gtsam::ManifoldPreintegrationT<BIAS>, BIAS>>;
  using FactorLegacy =
      std::conditional_t<Stock, gtsam::CombinedImuFactor,
                         gtsam::CombinedImuFactorGMT<PIMLegacy, BIAS>>;
  using Params = std::conditional_t<Stock, gtsam::PreintegrationCombinedParams,
                                    gtsam::PreintegrationCombinedParamsT<BIAS>>;

  using PIMSE23 = gtsam::PreintegratedCombinedMeasurements2T<
      gtsam::ManifoldPreintegrationSE23<BIAS>, BIAS>;
  using FactorSE23 = gtsam::CombinedImuFactor2T<PIMSE23, BIAS>;

  using PIM = std::conditional_t<UseSE23, PIMSE23, PIMLegacy>;
  using Factor = std::conditional_t<UseSE23, FactorSE23, FactorLegacy>;
  using StateType =
      std::conditional_t<UseSE23, gtsam::Se23, gtsam::NavState>;

  const double g0 = 9.81;
  const double dt = 1.0 / sd.freq();

  // --- Sensor noise parameters (same as run_longrange_simulation.m) ---
  double vrw, arw, bias_instability_acc, bias_instability_ars;
  if (opts.imu_grade == ImuGrade::FOG) {  // LCI-100 class
    arw = 0.005;                          // deg/sqrt(h)
    vrw = 30e-6 * g0 * 60.0;              // 30 ug/sqrt(Hz) -> m/s/sqrt(h)
    bias_instability_acc = 0.100;         // milli g
    bias_instability_ars = 0.05;          // deg per hour
  } else if (opts.imu_grade == ImuGrade::RLG) {  // HG9900 class
    arw = 0.0021;
    vrw = 0.0025 * 0.3048;                // ft/s/sqrt(h) -> m/s/sqrt(h)
    bias_instability_acc = 0.025;
    bias_instability_ars = 0.0021;
  } else if (opts.imu_grade == ImuGrade::CONSUMER) {  // consumer-grade MEMS
    arw = 0.5;
    vrw = 0.1;
    bias_instability_acc = 0.5;
    bias_instability_ars = 100.0;
  } else {  // tactical MEMS, STIM300 class (run_mems_short_simulation.m)
    arw = 0.15;
    vrw = 0.07;
    bias_instability_acc = 0.05;
    bias_instability_ars = 0.5;
  }
  // Correlation times: reuse the single source of truth (tau_acc/tau_gyro) so
  // the GM prior (mean-reversion) and the driving PSD below share one tau.
  const double T_acc = tau_acc;
  const double T_ars = tau_gyro;

  double sigma_v = vrw / 60.0;
  double sigma_q = (arw / 60.0) * deg2rad(1.0);

  // Stationary bias standard deviation (Allan bias-instability floor).
  const double sig_stat_acc = bias_instability_acc * (g0 / 1000.0);  // m/s^2
  const double sig_stat_ars =
      (bias_instability_ars / 3600.0) * deg2rad(1.0);  // rad/s
  // Stationary bias variance P_inf = sigma^2, dimensionally a variance.
  const double P_inf_acc = sig_stat_acc * sig_stat_acc;  // (m/s^2)^2
  const double P_inf_ars = sig_stat_ars * sig_stat_ars;  // (rad/s)^2
  const double t_eval = 1.0;  // horizon at which GM and Wiener variances match

  // Bias sigma used to initialise the driving Q (biasAccCovariance = sigma^2).
  // sigma^2 is then a continuous PSD with units (m/s^2)^2/s and (rad/s)^2/s.
  // GM uses the GM driving PSD 2*P_inf/tau; the Wiener (ConstantBias) branch
  // uses the PSD whose t_eval-integral equals the GM variance at t_eval, so
  // both bias methods share the same covariance at t = t_eval seconds.
  double sigma_b_acc, sigma_b_ars;
  if constexpr (std::is_same_v<BIAS, gtsam::imuBias::GaussMarkovBias>) {
    sigma_b_acc = std::sqrt((2.0 / T_acc) * P_inf_acc);
    sigma_b_ars = std::sqrt((2.0 / T_ars) * P_inf_ars);
  } else {
    sigma_b_acc =
        std::sqrt(P_inf_acc * (1.0 - std::exp(-2.0 * t_eval / T_acc)) / t_eval);
    sigma_b_ars =
        std::sqrt(P_inf_ars * (1.0 - std::exp(-2.0 * t_eval / T_ars)) / t_eval);
  }

  std::cout << "sigma_q: " << sigma_q << "\n";
  std::cout << "sigma_v: " << sigma_v << "\n";
  std::cout << "sigma_b_acc: " << sigma_b_acc << "\n";
  std::cout << "sigma_b_ars: " << sigma_b_ars << "\n";

  // Preintegration params
  auto p = Params::MakeSharedD(g0);
  p->accelerometerCovariance = gtsam::I_3x3 * sigma_v * sigma_v;
  p->gyroscopeCovariance = gtsam::I_3x3 * sigma_q * sigma_q;
  p->integrationCovariance = gtsam::I_3x3 * 1e-10;
  p->biasAccCovariance = gtsam::I_3x3 * sigma_b_acc * sigma_b_acc;
  p->biasOmegaCovariance = gtsam::I_3x3 * sigma_b_ars * sigma_b_ars;
  if (opts.ecef) p->omegaCoriolis = ecef::omega_ie;

  // --- Initial state ---
  // Use the ground-truth state at t=0 when requested (typical for the
  // aiding=none uncertainty-growth study); otherwise use the noisy
  // initial-estimate columns from the CSV.
  Eigen::Vector4d q0;
  gtsam::Point3 p0;
  gtsam::Vector3 v0;
  if (opts.init_from_truth) {
    Eigen::MatrixXd true_att0 = sd.true_att();
    Eigen::MatrixXd true_pos0 = sd.true_pos();
    Eigen::MatrixXd true_vel0 = sd.true_vel();
    q0 << true_att0(0, 0), true_att0(1, 0), true_att0(2, 0), true_att0(3, 0);
    p0 = Eigen::Vector3d(true_pos0(0, 0), true_pos0(1, 0), true_pos0(2, 0));
    v0 = Eigen::Vector3d(true_vel0(0, 0), true_vel0(1, 0), true_vel0(2, 0));
  } else {
    q0 = sd.init_att();  // qx, qy, qz, qw
    p0 = sd.init_pos();
    v0 = sd.init_vel();
  }
  gtsam::Rot3 R0 = gtsam::Rot3::Quaternion(q0(0), q0(1), q0(2), q0(3));
  // Prior attitude sigmas (body frame); with --init-att-sigma, the initial
  // errors are drawn from the prior.
  gtsam::Vector3 att_sigma(sd.A_att(), sd.A_att(), sd.A_att());
  if (opts.init_att_sigma_deg.norm() > 0.0) {
    att_sigma = opts.init_att_sigma_deg * deg2rad(1.0);
    std::mt19937 gen(1000 + opts.run);
    std::normal_distribution<double> nd;
    const gtsam::Vector3 delta(att_sigma(0) * nd(gen), att_sigma(1) * nd(gen),
                               att_sigma(2) * nd(gen));
    R0 = R0 * gtsam::Rot3::Expmap(delta);
    const gtsam::Point3 pose0_truth_p = p0;
    const gtsam::Vector3 v0_truth = v0;
    p0 += sd.A_pos() * gtsam::Vector3(nd(gen), nd(gen), nd(gen));
    v0 += sd.A_vel() * gtsam::Vector3(nd(gen), nd(gen), nd(gen));
    printf("Initial attitude error (body) [deg]: %.2f %.2f %.2f\n",
           rad2deg(delta(0)), rad2deg(delta(1)), rad2deg(delta(2)));
    if (opts.print_init) {
      const gtsam::Vector3 dp = p0 - pose0_truth_p, dv = v0 - v0_truth;
      printf("INIT_ERR %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
             delta(0), delta(1), delta(2), dp(0), dp(1), dp(2), dv(0), dv(1),
             dv(2));
      return;
    }
  }
  gtsam::Pose3 pose0(R0, p0);

  BIAS prior_bias;
  if constexpr (std::is_same_v<BIAS, gtsam::imuBias::GaussMarkovBias>) {
    prior_bias = gtsam::imuBias::GaussMarkovBias(
        gtsam::Vector3::Zero(), gtsam::Vector3::Zero(), tau_acc, tau_gyro);
  }

  // --- Prior noise models ---
  auto bias_noise = gtsam::noiseModel::Diagonal::Sigmas(
      (gtsam::Vector(6) << sd.A_acc_bias(), sd.A_acc_bias(), sd.A_acc_bias(),
       sd.A_gyro_bias(), sd.A_gyro_bias(), sd.A_gyro_bias())
          .finished());

  // RTK noise model
  auto gnss_noise = gtsam::noiseModel::Diagonal::Sigmas(
      (gtsam::Vector(3) << opts.gnss_sigma_h, opts.gnss_sigma_h,
       opts.gnss_sigma_v).finished());
  // ECEF: the NED sigmas rotated to ECEF at the measured position.
  auto gnss_noise_at = [&](const gtsam::Point3& z) -> gtsam::SharedNoiseModel {
    if (!opts.ecef) return gnss_noise;
    const gtsam::Matrix3 C = ecef::nedToEcef(z).matrix();
    const gtsam::Vector3 var(opts.gnss_sigma_h * opts.gnss_sigma_h,
                             opts.gnss_sigma_h * opts.gnss_sigma_h,
                             opts.gnss_sigma_v * opts.gnss_sigma_v);
    return gtsam::noiseModel::Gaussian::Covariance(C * var.asDiagonal() *
                                                   C.transpose());
  };

  // --- Fixed-lag smoother setup ---
  gtsam::ISAM2Params isam_params;
  isam_params.relinearizeSkip = 1;
  isam_params.relinearizeThreshold = 0.01;
  isam_params.findUnusedFactorSlots = true;
  // GTSAM 4.3.0's default CHOLESKY factorization throws Indeterminate on the
  // combined IMU + bias system here (the small bias-drift block makes it
  // numerically borderline for un-damped incremental Cholesky); QR is robust
  // and solves it. (4.3a1 tolerated Cholesky; batch LM still does via damping.)
  isam_params.factorization = gtsam::ISAM2Params::QR;
  gtsam::IncrementalFixedLagSmoother smoother(opts.smoother_lag, isam_params);

  // Insert priors
  gtsam::NonlinearFactorGraph graph;
  gtsam::Values values;
  gtsam::FixedLagSmoother::KeyTimestampMap timestamps;

  if constexpr (UseSE23) {
    // 9-dim ExtendedPose3 prior: order = (theta, nu, rho)
    auto epose_noise = gtsam::noiseModel::Diagonal::Sigmas(
        (gtsam::Vector(9) << att_sigma(0), att_sigma(1), att_sigma(2), sd.A_vel(),
         sd.A_vel(), sd.A_vel(), sd.A_pos(), sd.A_pos(), sd.A_pos())
            .finished());
    gtsam::Se23 ext0(R0, v0, p0);
    graph.addPrior<gtsam::Se23>(X(0), ext0, epose_noise);
    graph.addPrior<BIAS>(B(0), prior_bias, bias_noise);
    values.insert(X(0), ext0);
    values.insert(B(0), prior_bias);
    timestamps[X(0)] = 0.0;
    timestamps[B(0)] = 0.0;
  } else {
    auto pose_noise = gtsam::noiseModel::Diagonal::Sigmas(
        (gtsam::Vector(6) << att_sigma(0), att_sigma(1), att_sigma(2), sd.A_pos(),
         sd.A_pos(), sd.A_pos())
            .finished());
    auto vel_noise = gtsam::noiseModel::Isotropic::Sigma(3, sd.A_vel());
    graph.addPrior<gtsam::Pose3>(X(0), pose0, pose_noise);
    graph.addPrior<gtsam::Vector3>(V(0), v0, vel_noise);
    graph.addPrior<BIAS>(B(0), prior_bias, bias_noise);
    values.insert(X(0), pose0);
    values.insert(V(0), v0);
    values.insert(B(0), prior_bias);
    timestamps[X(0)] = 0.0;
    timestamps[V(0)] = 0.0;
    timestamps[B(0)] = 0.0;
  }

  smoother.update(graph, values, timestamps);

  // --- Preintegrator ---
  std::shared_ptr<PIM> preintegrated;
  if constexpr (UseSE23) {
    preintegrated = std::make_shared<PIM>(p, prior_bias,
                                          Eigen::Matrix<double, 15, 15>::Zero(),
                                          opts.increment, opts.cov_method);
  } else if constexpr (Stock) {
    preintegrated = std::make_shared<PIM>(p, prior_bias);
  } else {
    preintegrated = std::make_shared<PIM>(
        p, prior_bias, Eigen::Matrix<double, 15, 15>::Zero(),
        opts.legacy_use_gtsam_increment);
  }

  // Previous state (rolled forward). For SE23 it's an ExtendedPose3; for
  // legacy we keep a NavState composed of (pose, vel).
  StateType prev_state = [&] {
    if constexpr (UseSE23) {
      return gtsam::Se23(R0, v0, p0);
    } else {
      return gtsam::NavState(pose0, v0);
    }
  }();
  BIAS prev_bias_estimate = prior_bias;
  // ECEF: gravitation along the path predicted from the last keyframe,
  // coupled to the keyframe state through the gravity gradient.
  if constexpr (!Stock) {
    if (opts.ecef)
      preintegrated->setGravityAlongPath(prev_state, ecef::gravitation,
                                         ecef::gravitationGradient);
  }

  // IMU data
  Eigen::MatrixXd imu_f = sd.imu_f();
  Eigen::MatrixXd imu_w = sd.imu_w();
  Eigen::MatrixXd gnss_pos = sd.gnss_pos();
  Eigen::MatrixXd true_pos = sd.true_pos();
  Eigen::MatrixXd true_vel = sd.true_vel();
  Eigen::MatrixXd true_att = sd.true_att();       // 4 x N (qx, qy, qz, qw)
  Eigen::MatrixXd true_ab = sd.true_acc_bias();   // 3 x N
  Eigen::MatrixXd true_gb = sd.true_gyro_bias();  // 3 x N

  // Result storage
  std::vector<Eigen::Vector3d> est_pos, est_vel, pos_err, vel_err;
  std::vector<Eigen::Vector3d> att_err, acc_bias_err, gyro_bias_err;
  std::vector<gtsam::Rot3> est_att;
  std::vector<Eigen::Vector3d> est_acc_bias, est_gyro_bias;
  // 3-sigma bounds (15 states: att_rpy(3), pos_ned(3), vel_ned(3), ab(3),
  // gb(3))
  std::vector<Eigen::Matrix<double, 15, 1>> three_sigma;
  // Timestamp [s] of each logged result row (aligned with pos_err/three_sigma).
  std::vector<double> result_time;
  // 1 if a GPS factor was added at the logged keyframe, 0 in an outage.
  std::vector<int> gnss_used;
  // --full-cov: upper triangles of the attitude (Euler), velocity and
  // position (NED) covariances: [rr rp ry pp py yy] for each block.
  std::vector<Eigen::Matrix<double, 18, 1>> full_cov;
  auto upper = [](const Eigen::Matrix3d& C) {
    Eigen::Matrix<double, 6, 1> u;
    u << C(0, 0), C(0, 1), C(0, 2), C(1, 1), C(1, 2), C(2, 2);
    return u;
  };
  est_pos.push_back(p0);
  est_vel.push_back(v0);
  est_att.push_back(R0);

  // ECEF: C_ne (ECEF -> local NED at the true position) for the logged
  // errors, 3-sigma bounds, velocity and attitude; the logged position is in
  // the NED tangent plane at the start. Identity for --frame ned.
  const gtsam::Point3 r_origin = true_pos.col(0);
  const gtsam::Rot3 C_ne_origin =
      opts.ecef ? ecef::nedToEcef(r_origin).inverse() : gtsam::Rot3();
  auto C_ne_at = [&](uint64_t idx) {
    return opts.ecef ? ecef::nedToEcef(true_pos.col(idx)).inverse()
                     : gtsam::Rot3();
  };
  auto log_pos = [&](const gtsam::Point3& p_est) -> Eigen::Vector3d {
    return opts.ecef ? C_ne_origin.rotate(p_est - r_origin) : p_est;
  };

  int correction_count = 0;
  size_t prev_key = 0;  // key of the last keyframe (the IMU factor's start)

  const auto start_time = std::chrono::system_clock::now();

  // Optional run-length cap (0 disables).
  const uint64_t max_idx =
      (opts.duration > 0.0)
          ? std::min<uint64_t>(sd.N,
                               static_cast<uint64_t>(opts.duration / dt) + 1)
          : sd.N;

  // Aiding cadence: the CSV stores the IMU rate (freq) and the aiding rate
  // (aiding_freq) in Hz; the stride is their ratio. Read from the data so
  // changing the aiding rate in the simulator alone is honoured here.
  const uint16_t aiding_stride = std::max<uint16_t>(
      1, sd.freq() / std::max<uint16_t>(1, sd.aiding_freq()));

  for (uint64_t idx = 1; idx < max_idx; ++idx) {
    Eigen::Vector3d f = imu_f.row(idx).transpose();
    Eigen::Vector3d w = imu_w.row(idx).transpose();
    f += 0.5 * opts.nu_rot * dt * w.cross(f);
    preintegrated->integrateMeasurement(f, w, dt);

    bool is_update_step = (idx + 1) % aiding_stride == 0;

    if (is_update_step) {
      correction_count++;
      double timestamp = idx * dt;

      // ---------------------------------------------------------------
      // Aiding::None — pure prediction, no smoother update.
      //
      // Keep integrating the PIM (never reset) so the 15x15 preintMeasCov
      // grows monotonically, then read off 3-sigma bounds from it.
      // Covariance block layout in preintMeasCov_ (both variants):
      //   legacy: [R(0-2), pos(3-5), vel(6-8), ba(9-11), bg(12-14)]
      //   se23:   [theta(0-2), nu/vel(3-5), rho/pos(6-8), ba(9-11), bg(12-14)]
      // ---------------------------------------------------------------
      if (opts.aiding_scheme == Aiding::None) {
        gtsam::Rot3 R_est;
        gtsam::Point3 p_est;
        gtsam::Vector3 v_est;
        if constexpr (UseSE23) {
          gtsam::Se23 prop =
              preintegrated->predict(prev_state, prev_bias_estimate);
          R_est = prop.rotation();
          p_est = prop.x(1);
          v_est = prop.x(0);
        } else {
          gtsam::NavState prop =
              preintegrated->predict(prev_state, prev_bias_estimate);
          R_est = prop.pose().rotation();
          p_est = prop.pose().translation();
          v_est = prop.v();
        }
        // Do not update prev_state / prev_bias_estimate: we keep predicting
        // from the (truth-) initialised state using the accumulating PIM.

        // Logged in NED (identity for --frame ned).
        const gtsam::Rot3 C_ne = C_ne_at(idx);
        est_pos.push_back(log_pos(p_est));
        est_vel.push_back(C_ne.rotate(v_est));
        est_att.push_back(C_ne * R_est);
        est_acc_bias.push_back(prev_bias_estimate.accelerometer());
        est_gyro_bias.push_back(prev_bias_estimate.gyroscope());

        Eigen::Vector3d p_err = C_ne.rotate(
            p_est - Eigen::Vector3d(true_pos(0, idx), true_pos(1, idx),
                                    true_pos(2, idx)));
        Eigen::Vector3d v_err = C_ne.rotate(
            v_est - Eigen::Vector3d(true_vel(0, idx), true_vel(1, idx),
                                    true_vel(2, idx)));
        gtsam::Rot3 R_true =
            C_ne * gtsam::Rot3::Quaternion(true_att(0, idx), true_att(1, idx),
                                           true_att(2, idx), true_att(3, idx));
        R_est = C_ne * R_est;
        Eigen::Vector3d a_err(ssa(R_est.roll() - R_true.roll()),
                              ssa(R_est.pitch() - R_true.pitch()),
                              ssa(R_est.yaw() - R_true.yaw()));
        Eigen::Vector3d ab_err =
            prev_bias_estimate.accelerometer() -
            Eigen::Vector3d(true_ab(0, idx), true_ab(1, idx), true_ab(2, idx));
        Eigen::Vector3d gb_err =
            prev_bias_estimate.gyroscope() -
            Eigen::Vector3d(true_gb(0, idx), true_gb(1, idx), true_gb(2, idx));
        pos_err.push_back(p_err);
        vel_err.push_back(v_err);
        att_err.push_back(a_err);
        result_time.push_back(timestamp);
        gnss_used.push_back(0);
        acc_bias_err.push_back(ab_err);
        gyro_bias_err.push_back(gb_err);

        // 3-sigma from the preintegrated measurement covariance. It is in the
        // body frame at the predicted state (right perturbation of the delta,
        // R_i * dR = R_j; checked by Monte Carlo for both preintegrators), so
        // it is rotated with R_est to NED / Euler (CovarianceFrames.hpp).
        Eigen::Matrix<double, 15, 15> cov = preintegrated->preintMeasCov();
        Eigen::Matrix<double, 15, 1> sig3;
        sig3.segment<3>(0) =
            3.0 * parnav::sigmaEuler(R_est, cov.block<3, 3>(0, 0));
        if constexpr (UseSE23) {
          // SE23: vel at 3-5, pos at 6-8.
          sig3.segment<3>(6) = 3.0 * parnav::sigmaNed(R_est, cov.block<3, 3>(3, 3));
          sig3.segment<3>(3) = 3.0 * parnav::sigmaNed(R_est, cov.block<3, 3>(6, 6));
        } else {
          // Legacy: pos at 3-5, vel at 6-8.
          sig3.segment<3>(3) = 3.0 * parnav::sigmaNed(R_est, cov.block<3, 3>(3, 3));
          sig3.segment<3>(6) = 3.0 * parnav::sigmaNed(R_est, cov.block<3, 3>(6, 6));
        }
        // Bias blocks (same layout for both, IMU axes): acc 9-11, gyro 12-14.
        for (int k = 0; k < 6; ++k)
          sig3(9 + k) = 3.0 * std::sqrt(cov(9 + k, 9 + k));
        three_sigma.push_back(sig3);
        {
          const int vb = UseSE23 ? 3 : 6, pb = UseSE23 ? 6 : 3;
          Eigen::Matrix<double, 18, 1> fc;
          fc << upper(parnav::covEuler(R_est, cov.block<3, 3>(0, 0))),
              upper(parnav::covNed(R_est, cov.block<3, 3>(vb, vb))),
              upper(parnav::covNed(R_est, cov.block<3, 3>(pb, pb)));
          full_cov.push_back(fc);
        }

        if (correction_count % 100 == 0) {
          printf(
              "Step %llu/%llu (pred) | Pos: %.4f m | Vel: %.4f m/s | Att: "
              "%.4f deg\n",
              static_cast<unsigned long long>(idx),
              static_cast<unsigned long long>(sd.N), p_err.norm(), v_err.norm(),
              rad2deg(a_err.norm()));
        }
        continue;  // skip smoother update entirely
      }

      // GPS factor only when GNSS is available (NaN in an outage).
      gtsam::Point3 gps_meas(gnss_pos(0, idx), gnss_pos(1, idx),
                             gnss_pos(2, idx));
      const bool gnss_ok = gps_meas.allFinite();

      // Preintegration only between aiding measurements: no keyframe in an
      // outage. The preintegration continues from the last keyframe
      // prev_key; the output is its prediction.
      const bool skip_keyframe = !gnss_ok && !opts.outage_keyframes;

      // Bias predicted from the last keyframe: decays as exp(-T/tau) for GM,
      // constant for CB (same model as the bias residual of the IMU factor).
      auto predict_bias = [&]() -> BIAS {
        if constexpr (std::is_same_v<BIAS, gtsam::imuBias::GaussMarkovBias>) {
          const double T = preintegrated->deltaTij();
          return BIAS(prev_bias_estimate.accelerometer() *
                          std::exp(-T / prev_bias_estimate.tauAcc()),
                      prev_bias_estimate.gyroscope() *
                          std::exp(-T / prev_bias_estimate.tauGyro()),
                      prev_bias_estimate.tauAcc(), prev_bias_estimate.tauGyro());
        } else {
          return prev_bias_estimate;
        }
      };

      // IMU factor from the last keyframe to key k. ECEF: the noise model is
      // the residual covariance at the predicted attitude (rotating frame).
      auto make_imu_factor = [&](size_t k) {
        if constexpr (UseSE23) {
          if (opts.ecef)
            return Factor(X(prev_key), X(k), B(prev_key), B(k), *preintegrated,
                          preintegrated->predict(prev_state, prev_bias_estimate)
                              .rotation());
          return Factor(X(prev_key), X(k), B(prev_key), B(k), *preintegrated);
        } else {
          if constexpr (!Stock) {
            if (opts.ecef)
              return Factor(X(prev_key), V(prev_key), X(k), V(k), B(prev_key),
                            B(k), *preintegrated,
                            preintegrated->predict(prev_state, prev_bias_estimate)
                                .attitude());
          }
          return Factor(X(prev_key), V(prev_key), X(k), V(k), B(prev_key),
                        B(k), *preintegrated);
        }
      };

      // Predicted state at key k from the last keyframe, into values.
      auto insert_prediction = [&](gtsam::Values& vals, size_t k,
                                   const BIAS& b) {
        if constexpr (UseSE23) {
          vals.insert(X(k), preintegrated->predict(prev_state, prev_bias_estimate));
        } else {
          gtsam::NavState s =
              preintegrated->predict(prev_state, prev_bias_estimate);
          vals.insert(X(k), s.pose());
          vals.insert(V(k), s.v());
        }
        vals.insert(B(k), b);
      };

      gtsam::Rot3 R_est;
      gtsam::Point3 p_est;
      gtsam::Vector3 v_est;
      BIAS bias_est;
      gtsam::Matrix x_cov, v_cov, b_cov;  // v_cov: legacy only
      bool cov_ok = true;

      if (skip_keyframe) {
        // Prediction from the last keyframe. Its covariance: marginals of a
        // copy of the smoother window plus the IMU factor to a temporary key,
        // so it includes the uncertainty at the last keyframe.
        bias_est = predict_bias();
        const size_t k_tmp = correction_count;
        gtsam::NonlinearFactorGraph g_tmp = smoother.getFactors();
        g_tmp.add(make_imu_factor(k_tmp));
        gtsam::Values v_tmp = smoother.calculateEstimate();
        insert_prediction(v_tmp, k_tmp, bias_est);
        if constexpr (UseSE23) {
          const auto s = v_tmp.at<gtsam::Se23>(X(k_tmp));
          R_est = s.rotation();
          p_est = s.x(1);
          v_est = s.x(0);
        } else {
          R_est = v_tmp.at<gtsam::Pose3>(X(k_tmp)).rotation();
          p_est = v_tmp.at<gtsam::Pose3>(X(k_tmp)).translation();
          v_est = v_tmp.at<gtsam::Vector3>(V(k_tmp));
        }
        try {
          gtsam::Marginals marg(g_tmp, v_tmp, gtsam::Marginals::QR);
          x_cov = marg.marginalCovariance(X(k_tmp));
          if constexpr (!UseSE23) v_cov = marg.marginalCovariance(V(k_tmp));
          b_cov = marg.marginalCovariance(B(k_tmp));
        } catch (const std::exception& e) {
          cov_ok = false;
        }
      } else {
        graph.resize(0);
        values.clear();
        timestamps.clear();

        // IMU factor from the last keyframe (one long factor after an
        // outage) and the predicted initial values.
        graph.add(make_imu_factor(correction_count));
        insert_prediction(values, correction_count, predict_bias());
        timestamps[X(correction_count)] = timestamp;
        if constexpr (!UseSE23) timestamps[V(correction_count)] = timestamp;
        timestamps[B(correction_count)] = timestamp;

        if (gnss_ok) {
          if constexpr (UseSE23) {
            graph.add(GPSFactorSE23(X(correction_count), gps_meas,
                                    gnss_noise_at(gps_meas)));
          } else {
            graph.add(gtsam::GPSFactor(X(correction_count), gps_meas,
                                       gnss_noise_at(gps_meas)));
          }
        }

        // Update smoother
        smoother.update(graph, values, timestamps);

        // Extract results
        gtsam::Values result = smoother.calculateEstimate();
        if constexpr (UseSE23) {
          auto ext = result.at<gtsam::Se23>(X(correction_count));
          prev_state = ext;
          R_est = ext.rotation();
          p_est = ext.x(1);
          v_est = ext.x(0);
        } else {
          prev_state =
              gtsam::NavState(result.at<gtsam::Pose3>(X(correction_count)),
                              result.at<gtsam::Vector3>(V(correction_count)));
          R_est = prev_state.pose().rotation();
          p_est = prev_state.pose().translation();
          v_est = prev_state.v();
        }
        prev_bias_estimate = result.at<BIAS>(B(correction_count));
        bias_est = prev_bias_estimate;
        prev_key = correction_count;

        preintegrated->resetIntegrationAndSetBias(prev_bias_estimate);
        if constexpr (!Stock) {
          if (opts.ecef)
            preintegrated->setGravityAlongPath(prev_state, ecef::gravitation,
                                               ecef::gravitationGradient);
        }

        try {
          x_cov = smoother.marginalCovariance(X(correction_count));
          if constexpr (!UseSE23)
            v_cov = smoother.marginalCovariance(V(correction_count));
          b_cov = smoother.marginalCovariance(B(correction_count));
        } catch (const std::exception& e) {
          cov_ok = false;
        }
      }

      // Store estimates (logged in NED; identity for --frame ned)
      const gtsam::Rot3 C_ne = C_ne_at(idx);
      est_pos.push_back(log_pos(p_est));
      est_vel.push_back(C_ne.rotate(v_est));
      est_att.push_back(C_ne * R_est);
      est_acc_bias.push_back(bias_est.accelerometer());
      est_gyro_bias.push_back(bias_est.gyroscope());

      // Compute errors
      Eigen::Vector3d p_err = C_ne.rotate(
          p_est -
          Eigen::Vector3d(true_pos(0, idx), true_pos(1, idx), true_pos(2, idx)));
      Eigen::Vector3d v_err = C_ne.rotate(
          v_est -
          Eigen::Vector3d(true_vel(0, idx), true_vel(1, idx), true_vel(2, idx)));

      // Attitude error (Euler angles): R_err = R_true^T * R_est
      gtsam::Rot3 R_true =
          C_ne * gtsam::Rot3::Quaternion(true_att(0, idx), true_att(1, idx),
                                         true_att(2, idx), true_att(3, idx));
      R_est = C_ne * R_est;
      Eigen::Vector3d a_err(ssa(R_est.roll() - R_true.roll()),
                            ssa(R_est.pitch() - R_true.pitch()),
                            ssa(R_est.yaw() - R_true.yaw()));

      // Bias errors
      Eigen::Vector3d ab_err =
          bias_est.accelerometer() -
          Eigen::Vector3d(true_ab(0, idx), true_ab(1, idx), true_ab(2, idx));
      Eigen::Vector3d gb_err =
          bias_est.gyroscope() -
          Eigen::Vector3d(true_gb(0, idx), true_gb(1, idx), true_gb(2, idx));

      pos_err.push_back(p_err);
      vel_err.push_back(v_err);
      att_err.push_back(a_err);
      result_time.push_back(timestamp);
      gnss_used.push_back(gnss_ok ? 1 : 0);
      acc_bias_err.push_back(ab_err);
      gyro_bias_err.push_back(gb_err);

      // 3-sigma bounds from the marginal covariances, in the frames of the
      // logged errors: NED for position/velocity, Euler angles for the
      // attitude (the marginals are in the body frame; CovarianceFrames.hpp).
      // Legacy: Pose3 cov 6x6 [rot(3), pos(3)], Vel 3x3 (NED), Bias 6x6.
      // SE23:   ExtendedPose3 cov 9x9 [theta(3), nu(3), rho(3)], Bias 6x6.
      Eigen::Matrix<double, 15, 1> sig3;
      sig3.setZero();
      if (cov_ok) {
        sig3.segment<3>(0) =
            3.0 * parnav::sigmaEuler(R_est, x_cov.block<3, 3>(0, 0));
        if constexpr (UseSE23) {
          sig3.segment<3>(6) =
              3.0 * parnav::sigmaNed(R_est, x_cov.block<3, 3>(3, 3));
          sig3.segment<3>(3) =
              3.0 * parnav::sigmaNed(R_est, x_cov.block<3, 3>(6, 6));
        } else {
          sig3.segment<3>(3) =
              3.0 * parnav::sigmaNed(R_est, x_cov.block<3, 3>(3, 3));
          // nav frame (ECEF: rotated to NED)
          sig3.segment<3>(6) = 3.0 * (C_ne.matrix() * v_cov *
                                      C_ne.matrix().transpose())
                                         .diagonal()
                                         .cwiseSqrt();
        }
        for (int k = 0; k < 6; ++k)
          sig3(9 + k) = 3.0 * std::sqrt(b_cov(k, k));  // IMU axes
      }
      three_sigma.push_back(sig3);
      {
        Eigen::Matrix<double, 18, 1> fc = Eigen::Matrix<double, 18, 1>::Zero();
        if (cov_ok) {
          Eigen::Matrix3d Cv;
          if constexpr (UseSE23)
            Cv = parnav::covNed(R_est, x_cov.block<3, 3>(3, 3));
          else
            Cv = C_ne.matrix() * v_cov.block<3, 3>(0, 0) *
                 C_ne.matrix().transpose();  // nav frame -> NED
          fc << upper(parnav::covEuler(R_est, x_cov.block<3, 3>(0, 0))),
              upper(Cv),
              upper(parnav::covNed(R_est,
                                   x_cov.block<3, 3>(UseSE23 ? 6 : 3,
                                                     UseSE23 ? 6 : 3)));
        }
        full_cov.push_back(fc);
      }

      if (correction_count % 100 == 0) {
        printf("Step %llu/%llu | Pos: %.4f m | Vel: %.4f m/s | Att: %.4f deg\n",
               static_cast<unsigned long long>(idx),
               static_cast<unsigned long long>(sd.N), p_err.norm(),
               v_err.norm(), rad2deg(a_err.norm()));
      }
    }
  }

  auto end_time = std::chrono::system_clock::now();
  std::chrono::duration<double> elapsed = end_time - start_time;
  printf("Elapsed time: %.3f s | Data horizon: %.1f s\n", elapsed.count(),
         sd.N * dt);

  // --- Export results to CSV ---
  std::string bias_tag =
      std::is_same_v<BIAS, gtsam::imuBias::GaussMarkovBias> ? "gm" : "cb";
  std::string se23_tag = UseSE23 ? "_se23" : Stock ? "_gtsam" : "";
  std::string output_file =
      opts.output_dir + "longrange_" +
      (opts.tag.empty() ? case_tag(opts.imu_grade, opts.observable, opts.rtk,
                                   opts.ecef)
                        : opts.tag) +
      "_" + bias_tag + se23_tag + opts.output_suffix + ".csv";
  std::ofstream out(output_file);
  if (!out) {
    std::cerr << "Error: Could not open output file " << output_file << "\n";
    return;
  }

  out << "t,"
      << "pos_n,pos_e,pos_d,vel_n,vel_e,vel_d,roll,pitch,yaw,"
      << "pos_err_n,pos_err_e,pos_err_d,vel_err_n,vel_err_e,vel_err_d,"
      << "att_err_roll,att_err_pitch,att_err_yaw,"
      << "acc_bias_err_x,acc_bias_err_y,acc_bias_err_z,"
      << "gyro_bias_err_x,gyro_bias_err_y,gyro_bias_err_z,"
      << "sig3_roll,sig3_pitch,sig3_yaw,"
      << "sig3_pos_n,sig3_pos_e,sig3_pos_d,"
      << "sig3_vel_n,sig3_vel_e,sig3_vel_d,"
      << "sig3_ab_x,sig3_ab_y,sig3_ab_z,"
      << "sig3_gb_x,sig3_gb_y,sig3_gb_z,gnss";
  if (opts.full_cov) {
    for (const char* b : {"att", "vel", "pos"})
      for (const char* c : {"00", "01", "02", "11", "12", "22"})
        out << ",cov_" << b << "_" << c;
  }
  out << "\n";

  size_t n_results = std::min(est_pos.size(), pos_err.size());
  for (size_t i = 0; i < n_results; ++i) {
    const auto& ep = est_pos[i + 1];  // skip initial
    const auto& ev = est_vel[i + 1];
    const auto& ea = est_att[i + 1];
    const auto& pe = pos_err[i];
    const auto& ve = vel_err[i];
    const auto& ae = att_err[i];
    const auto& abe = acc_bias_err[i];
    const auto& gbe = gyro_bias_err[i];
    const auto& s3 = three_sigma[i];
    const double ts = i < result_time.size() ? result_time[i] : i * dt;
    char buf[2048];
    snprintf(buf, sizeof(buf),
             "%.6f,"
             "%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,"
             // Errors and 3-sigma in %e: the FOG gyro bias is ~1e-7 rad/s.
             "%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,"
             "%.6e,%.6e,%.6e,"
             "%.6e,%.6e,%.6e,"
             "%.6e,%.6e,%.6e,"
             "%.6e,%.6e,%.6e,"
             "%.6e,%.6e,%.6e,"
             "%.6e,%.6e,%.6e,"
             "%.6e,%.6e,%.6e,"
             "%.6e,%.6e,%.6e,%d",
             ts, ep.x(), ep.y(), ep.z(), ev.x(), ev.y(), ev.z(), ea.roll(),
             ea.pitch(), ea.yaw(), pe.x(), pe.y(), pe.z(), ve.x(), ve.y(),
             ve.z(), ae.x(), ae.y(), ae.z(), abe.x(), abe.y(), abe.z(), gbe.x(),
             gbe.y(), gbe.z(), s3(0), s3(1), s3(2), s3(3), s3(4), s3(5), s3(6),
             s3(7), s3(8), s3(9), s3(10), s3(11), s3(12), s3(13), s3(14),
             i < gnss_used.size() ? gnss_used[i] : 0);
    out << buf;
    if (opts.full_cov) {
      for (int k = 0; k < 18; ++k) {
        snprintf(buf, sizeof(buf), ",%.6e", i < full_cov.size() ? full_cov[i](k) : 0.0);
        out << buf;
      }
    }
    out << "\n";
  }

  printf("Saved results to %s\n", output_file.c_str());

  printf("Preintegration: %s\n", UseSE23 ? "ManifoldSE23" : "Manifold");
}

// ============================================================================
// Main
// ============================================================================

namespace {

void print_usage(const char* prog) {
  std::cerr
      << "Usage: " << prog << " [options]\n"
      << "  --bias {gm|cb}           bias model (default: gm)\n"
      << "                           gm = 1st-order Gauss-Markov,\n"
      << "                           cb = constant / random-walk bias\n"
      << "  --preint {se23|legacy|gtsam}  preintegrator (default: se23)\n"
      << "                           se23   = ManifoldPreintegrationSE23 +\n"
      << "                                    CombinedImuFactor2 on "
         "ExtendedPose3\n"
      << "                           legacy = ManifoldPreintegration +\n"
      << "                                    CombinedImuFactor on (Pose3, "
         "Vector3)\n"
      << "                           gtsam  = stock GTSAM 4.3 Preintegrated"
         "CombinedMeasurements +\n"
      << "                                    CombinedImuFactor (cb, ned only)\n"
      << "  --imu {fog|rlg}          IMU grade (default: fog)\n"
      << "                           fog = LCI-100 class, rlg = HG9900 class\n"
      << "  --profile {nominal|observable}  flight profile data set (default:\n"
      << "                           nominal); observable = S-turns and speed\n"
      << "                           changes before each outage (*_obs files;\n"
      << "                           nominal = *_nom files)\n"
      << "  --aiding {gnss|none}     aiding scheme (default: gnss)\n"
      << "  --lag <s>                smoother lag (default 5)\n"
      << "  --init-att-sigma r,p,y   draw initial attitude errors with these\n"
      << "                           sigmas [deg] (and pos/vel from the CSV)\n"
      << "  --print-init             print the drawn initial errors (INIT_ERR\n"
      << "                           line) and stop\n"
      << "  --aiding-source {gnss|rtk}  aiding data set and default sigma:\n"
      << "                           gnss 1.5/3 m (default, *_gnss files),\n"
      << "                           rtk 0.02/0.04 m (original files)\n"
      << "  --gnss-sigma h,v         override the aiding position sigma [m]\n"
      << "  --frame {ned|ecef}       navigation frame (default: ned); ecef =\n"
      << "                           *_ecef files, rotating WGS-84 Earth.\n"
      << "                           Errors are logged in local NED, the\n"
      << "                           position in the NED plane at the start\n"
      << "  --outage-keyframes       keyframe (no GPS factor) at each aiding\n"
      << "                           epoch in an outage (default: off, one\n"
      << "                           IMU factor spans the outage)\n"
      << "  --imu mems               tactical MEMS (STIM300 class)\n"
      << "  --imu consumer           consumer-grade MEMS (gyro bias 100 deg/h)\n"
      << "  --tag <str>              output name tag (default <grade>_<nom|obs>)\n"
      << "  --full-cov               append full 3x3 att/vel/pos covariances\n"
      << "                           none = IMU-only; auto-enables init\n"
      << "                                  from ground truth\n"
      << "  --covmethod {brossard|ours|vanloan}  se23 process-noise method\n"
      << "                           (default: ours)\n"
      << "  --increment {simple|full}  se23 increment model (default: full)\n"
      << "  --nu-rot <c>             velocity rotation compensation of the\n"
      << "                           IMU data: f += c/2 dt (w x f) (default 0;\n"
      << "                           1 for an increment with the start R only)\n"
      << "  --legacy-increment {gtsam|full}  SE3/NavState increment: gtsam =\n"
      << "                             native NavState::update, full = piecewise\n"
      << "                             constant-body-IMU (default: full)\n"
      << "  --duration <seconds>     cap run length (0 = full data, default "
         "0)\n"
      << "  --with-noise|--no-noise  use the _noisy input variant (default "
         "on);\n"
      << "                           --no-noise selects the noiseless data\n"
      << "  --with-bias|--no-bias    use the _biased input variant (default "
         "on);\n"
      << "                           --no-bias selects the biasless data\n"
      << "  --aiding-hz <N>          aiding rate [Hz] in the input filename\n"
      << "                           (default 1 -> _aided_at_1Hz); the "
         "stride\n"
      << "                           is derived from the CSV "
         "(imu_hz/aiding_hz)\n"
      << "  --run <N>                Monte Carlo run index in the input\n"
      << "                           filename (longrange_<grade>_<N>_..., "
         "default 1)\n"
      << "  --init-from-truth        initialise state from truth columns\n"
      << "                           (default on when --aiding none)\n"
      << "  --data-dir <path>        directory of the input CSVs\n"
      << "  --input <path>           input simulation CSV (overrides\n"
      << "                           --with-noise/--with-bias selection)\n"
      << "  --output-dir <path>      output directory for result CSVs\n"
      << "  --output-suffix <str>    suffix appended before .csv\n"
      << "                           (e.g. _none_10s)\n"
      << "  -h, --help               show this help and exit\n";
}

bool parse_args(int argc, char** argv, Options& opts) {
  auto need_value = [&](int i, const std::string& flag) {
    if (i + 1 >= argc) {
      std::cerr << "Error: " << flag << " requires a value\n";
      return false;
    }
    return true;
  };
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    if (a == "-h" || a == "--help") {
      print_usage(argv[0]);
      std::exit(0);
    } else if (a == "--bias") {
      if (!need_value(i, a)) return false;
      std::string v = argv[++i];
      if (v == "gm")
        opts.use_gauss_markov = true;
      else if (v == "cb")
        opts.use_gauss_markov = false;
      else {
        std::cerr << "Unknown --bias value: " << v << "\n";
        return false;
      }
    } else if (a == "--preint") {
      if (!need_value(i, a)) return false;
      std::string v = argv[++i];
      if (v == "se23")
        opts.use_se23 = true;
      else if (v == "legacy")
        opts.use_se23 = false;
      else if (v == "gtsam") {
        opts.use_se23 = false;
        opts.use_stock = true;
      }
      else {
        std::cerr << "Unknown --preint value: " << v << "\n";
        return false;
      }
    } else if (a == "--covmethod") {
      if (!need_value(i, a)) return false;
      std::string v = argv[++i];
      if (v == "brossard")
        opts.cov_method = gtsam::SE23CovarianceMethod::Brossard;
      else if (v == "ours")
        opts.cov_method = gtsam::SE23CovarianceMethod::Ours;
      else if (v == "vanloan")
        opts.cov_method = gtsam::SE23CovarianceMethod::VanLoan;
      else {
        std::cerr << "Unknown --covmethod value: " << v << "\n";
        return false;
      }
    } else if (a == "--increment") {
      if (!need_value(i, a)) return false;
      std::string v = argv[++i];
      if (v == "simple")
        opts.increment = gtsam::SE23IncrementModel::SimpleGlobalAcc;
      else if (v == "full")
        opts.increment = gtsam::SE23IncrementModel::ConstantBodyImu;
      else {
        std::cerr << "Unknown --increment value: " << v << "\n";
        return false;
      }
    } else if (a == "--nu-rot") {
      if (!need_value(i, a)) return false;
      opts.nu_rot = std::stod(argv[++i]);
    } else if (a == "--legacy-increment") {
      if (!need_value(i, a)) return false;
      std::string v = argv[++i];
      if (v == "full")
        opts.legacy_use_gtsam_increment = false;
      else if (v == "gtsam")
        opts.legacy_use_gtsam_increment = true;
      else {
        std::cerr << "Unknown --legacy-increment value: " << v
                  << " (expected gtsam|full)\n";
        return false;
      }
    } else if (a == "--profile") {
      if (!need_value(i, a)) return false;
      std::string v = argv[++i];
      if (v == "nominal")
        opts.observable = false;
      else if (v == "observable")
        opts.observable = true;
      else {
        std::cerr << "Unknown --profile value: " << v
                  << " (expected nominal|observable)\n";
        return false;
      }
    } else if (a == "--lag") {
      if (!need_value(i, a)) return false;
      opts.smoother_lag = std::stod(argv[++i]);
    } else if (a == "--init-att-sigma") {
      if (!need_value(i, a)) return false;
      if (std::sscanf(argv[++i], "%lf,%lf,%lf", &opts.init_att_sigma_deg(0),
                      &opts.init_att_sigma_deg(1),
                      &opts.init_att_sigma_deg(2)) != 3) {
        std::cerr << "--init-att-sigma expects r,p,y [deg]\n";
        return false;
      }
    } else if (a == "--print-init") {
      opts.print_init = true;
    } else if (a == "--gnss-sigma") {
      if (!need_value(i, a)) return false;
      if (std::sscanf(argv[++i], "%lf,%lf", &opts.gnss_sigma_h,
                      &opts.gnss_sigma_v) != 2) {
        std::cerr << "--gnss-sigma expects h,v [m]\n";
        return false;
      }
    } else if (a == "--tag") {
      if (!need_value(i, a)) return false;
      opts.tag = argv[++i];
    } else if (a == "--full-cov") {
      opts.full_cov = true;
    } else if (a == "--frame") {
      if (!need_value(i, a)) return false;
      std::string v = argv[++i];
      if (v == "ned")
        opts.ecef = false;
      else if (v == "ecef")
        opts.ecef = true;
      else {
        std::cerr << "Unknown --frame value: " << v << " (expected ned|ecef)\n";
        return false;
      }
    } else if (a == "--outage-keyframes") {
      opts.outage_keyframes = true;
    } else if (a == "--aiding-source") {
      if (!need_value(i, a)) return false;
      std::string v = argv[++i];
      if (v == "gnss")
        opts.rtk = false;
      else if (v == "rtk")
        opts.rtk = true;
      else {
        std::cerr << "Unknown --aiding-source value: " << v
                  << " (expected gnss|rtk)\n";
        return false;
      }
    } else if (a == "--imu") {
      if (!need_value(i, a)) return false;
      std::string v = argv[++i];
      if (v == "fog")
        opts.imu_grade = ImuGrade::FOG;
      else if (v == "rlg")
        opts.imu_grade = ImuGrade::RLG;
      else if (v == "mems")
        opts.imu_grade = ImuGrade::MEMS;
      else if (v == "consumer")
        opts.imu_grade = ImuGrade::CONSUMER;
      else {
        std::cerr << "Unknown --imu value: " << v
                  << " (expected fog|rlg|mems|consumer)\n";
        return false;
      }
    } else if (a == "--aiding") {
      if (!need_value(i, a)) return false;
      std::string v = argv[++i];
      if (v == "gnss")
        opts.aiding_scheme = Aiding::GNSS;
      else if (v == "none")
        opts.aiding_scheme = Aiding::None;
      else {
        std::cerr << "Unknown --aiding value: " << v << "\n";
        return false;
      }
    } else if (a == "--duration") {
      if (!need_value(i, a)) return false;
      opts.duration = std::stod(argv[++i]);
    } else if (a == "--with-noise") {
      opts.with_noise = true;
    } else if (a == "--no-noise") {
      opts.with_noise = false;
    } else if (a == "--with-bias") {
      opts.with_bias = true;
    } else if (a == "--no-bias") {
      opts.with_bias = false;
    } else if (a == "--aiding-hz") {
      if (!need_value(i, a)) return false;
      opts.aiding_hz = std::stoi(argv[++i]);
    } else if (a == "--run") {
      if (!need_value(i, a)) return false;
      opts.run = std::stoi(argv[++i]);
    } else if (a == "--init-from-truth") {
      opts.init_from_truth = true;
    } else if (a == "--output-suffix") {
      if (!need_value(i, a)) return false;
      opts.output_suffix = argv[++i];
    } else if (a == "--data-dir") {
      if (!need_value(i, a)) return false;
      opts.data_dir = argv[++i];
      if (!opts.data_dir.empty() && opts.data_dir.back() != '/')
        opts.data_dir.push_back('/');
    } else if (a == "--input") {
      if (!need_value(i, a)) return false;
      opts.input_file = argv[++i];
    } else if (a == "--output-dir") {
      if (!need_value(i, a)) return false;
      opts.output_dir = argv[++i];
      if (!opts.output_dir.empty() && opts.output_dir.back() != '/')
        opts.output_dir.push_back('/');
    } else {
      std::cerr << "Unknown argument: " << a << "\n";
      print_usage(argv[0]);
      return false;
    }
  }
  return true;
}

}  // namespace

int main(int argc, char* argv[]) {
  Options opts;
  if (!parse_args(argc, argv, opts)) return 1;

  // Resolve the input file from the noise/bias flags unless --input overrode
  // it.
  if (opts.input_file.empty()) {
    opts.input_file =
        build_input_file(opts.data_dir, opts.imu_grade, opts.observable,
                         opts.rtk, opts.ecef, opts.with_noise, opts.with_bias,
                         opts.aiding_hz, opts.run);
  }
  if (opts.gnss_sigma_h < 0.0) {  // default sigma of the aiding source
    opts.gnss_sigma_h = opts.rtk ? sigma_rtk_h : sigma_gnss_h;
    opts.gnss_sigma_v = opts.rtk ? sigma_rtk_v : sigma_gnss_v;
  }

  // No-aiding runs default to initialising at ground truth so the plot shows
  // pure covariance growth (errors start at zero).
  if (opts.aiding_scheme == Aiding::None) {
    opts.init_from_truth = true;
  }

  printf("Reading simulation data from: %s\n", opts.input_file.c_str());
  auto sd = read_simulation_csv(opts.input_file);
  if (!sd) {
    return 1;
  }
  printf("Loaded %llu time steps at %d Hz\n",
         static_cast<unsigned long long>(sd->N), sd->freq());
  printf("IMU grade: %s\n", grade_name(opts.imu_grade));
  printf("Mode: %s\n", opts.use_se23 ? "SE_2(3) CombinedImuFactor2"
                                     : "Legacy CombinedImuFactor");
  const char* aiding_name =
      opts.aiding_scheme == Aiding::GNSS ? "RTK (with outages)"
                                         : "None (IMU-only)";
  printf("Aiding: %s\n", aiding_name);
  if (opts.duration > 0.0) printf("Duration cap: %.1f s\n", opts.duration);
  if (opts.init_from_truth) printf("Initial state: ground truth\n");

  // Runtime dispatch to the 4 (BIAS, UseSE23) template instantiations.
  using GM = gtsam::imuBias::GaussMarkovBias;
  using CB = gtsam::imuBias::ConstantBias;

  if (opts.use_stock && opts.use_gauss_markov) {
    std::cerr << "--preint gtsam supports only --bias cb\n";
    return 1;
  }
  try {
    if (opts.use_gauss_markov) {
      printf(
          "Using 1st-order Gauss-Markov bias model (tau_acc=%.0f s, "
          "tau_gyro=%.0f s)\n",
          tau_acc, tau_gyro);
      if (opts.use_se23)
        run_estimation<GM, true>(*sd, opts);
      else
        run_estimation<GM, false>(*sd, opts);
    } else if (opts.use_stock) {
      printf("Using stock GTSAM 4.3 CombinedImuFactor (constant bias)\n");
      if (opts.ecef) {
        std::cerr << "--preint gtsam supports only --frame ned\n";
        return 1;
      }
      run_estimation<CB, false, true>(*sd, opts);
    } else {
      printf("Using constant (random walk) bias model\n");
      if (opts.use_se23)
        run_estimation<CB, true>(*sd, opts);
      else
        run_estimation<CB, false>(*sd, opts);
    }
  } catch (const gtsam::IndeterminateSystemException& e) {
    std::cerr << "IndeterminateSystemException: " << e.what() << "\n";
  } catch (const std::exception& e) {
    std::cerr << "Exception: " << e.what() << "\n";
  }

  return 0;
}
