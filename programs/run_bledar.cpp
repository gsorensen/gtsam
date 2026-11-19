/**
 * @file run_bledar.cpp
 * @brief Multirotor BLE/DAR fixed-lag smoother, templated on the four
 *        {SE3, SE23} x {ConstantBias, GaussMarkovBias} combinations.
 *
 * Adapted from run_multirotor_cs_df.cpp. Barometer support removed. The
 * compile-time PoseParam is now a runtime choice (--preint), and the aiding is
 * a single simple mode selected per run:
 *
 *   --aiding {gnss|pars|uwb}   gnss = RTK position (GPS factor)
 *                              pars = DF azimuth/elevation + CS range (radio)
 *                              uwb  = ranges to the fixed UWB anchors
 *   --preint {se3|se23}        (default se3)
 *   --bias   {cb|gm}           (default cb)
 *   --robust {none|gm|tukey}   (default gm)
 *
 * Ground truth for the error/RMSE plots is the RTK position, linearly
 * interpolated to the estimator timesteps. Velocity/attitude/bias have no
 * truth (their error columns are written as zero). Results are written to
 * <output-dir>bledar_{cb,gm}{,_se23}.csv in the same column layout the
 * plot_3sigma.py plotter expects.
 */

#include <gtsam/geometry/ExtendedPose3.h>
#include <gtsam/geometry/Pose3.h>
#include <gtsam/geometry/Rot3.h>
#include <gtsam/inference/Symbol.h>
#include <gtsam/linear/NoiseModel.h>
#include <gtsam/navigation/CombinedImuFactor.h>
#include <gtsam/navigation/CombinedImuFactor2.h>
#include <gtsam/navigation/CombinedImuFactorGM.h>
#include <gtsam/navigation/PreintegrationCombinedParamsT.h>
#include <gtsam/navigation/GPSFactor.h>
#include <gtsam/navigation/ImuBias.h>
#include <gtsam/navigation/ManifoldPreintegration.h>
#include <gtsam/navigation/ManifoldPreintegrationSE23.h>
#include <gtsam/navigation/NavState.h>
#include <gtsam/nonlinear/ISAM2.h>
#include <gtsam/nonlinear/IncrementalFixedLagSmoother.h>
#include <gtsam/nonlinear/NonlinearFactorGraph.h>
#include <gtsam/nonlinear/Values.h>

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

#include "AzimuthFactor.hpp"
#include "CovarianceFrames.hpp"
#include "ElevationFactor.hpp"
#include "RangeFactor.hpp"

using gtsam::symbol_shorthand::B;
using gtsam::symbol_shorthand::V;
using gtsam::symbol_shorthand::X;

static inline double deg2rad(double d) { return d * M_PI / 180.0; }

// ============================================================================
// Options
// ============================================================================

enum class Aiding { Gnss, Pars, Uwb };
enum class Robust { None, GemanMcClure, Tukey };

struct Options {
  bool use_se23 = false;
  bool use_gm = false;
  Aiding aiding = Aiding::Gnss;
  // Robust kernel on the PARS and UWB factors (not GNSS). Default
  // Geman-McClure: 24% of the CS ranges after the 400 s handover are outside
  // 3-sigma (up to 121 m). Without a kernel each outlier gives a Down error
  // spike and Down is only ~50% inside 3-sigma; with gm the PARS-phase
  // position RMSE falls from 16.1 to 3.4 m and Down is 99% inside 3-sigma.
  Robust robust = Robust::GemanMcClure;
  double switch_time = 400.0;  // pars/uwb: bootstrap with GNSS until this [s]
  // GNSS position noise sigma [m], horizontal (N, E) and vertical (D). The RTK
  // is carrier-fixed (receiver accuracy ~0.01 m), but a small sigma made the
  // GNSS-outage prediction worse. 0.5/1.0 gives ~2.5x narrower 3-sigma bounds
  // than 1.5/3.0, stays conservative, and changes the outage RMSE little.
  double gnss_sigma_h = 0.5, gnss_sigma_v = 1.0;

  std::string base_path =
      "/Users/ghms/ws/ntnu/parnav/ieee_fusion_cs_df_data/aiding_proper";
  std::string output_dir =
      "/Users/ghms/ws/ntnu/parnav_ins_simulator/results/";

  // Datasheet white-noise inflation, per axis (x, y, z) -- covers in-flight
  // vibration. A single value on the CLI sets all three axes.
  Eigen::Vector3d acc_noise_scaling = Eigen::Vector3d::Constant(33.0);
  Eigen::Vector3d gyro_noise_scaling = Eigen::Vector3d::Constant(100.0);
  // Site for the local normal gravity (WGS84). Defaults: UAV moving-base
  // NAV_PVT (drone flight_088, sensor_0) mean over the static window before
  // take-off (5.1-238.1 s): lat 63.3968001 deg, height above ellipsoid
  // 138.940 m. The static calibration uses this g. In flight the UAV is at
  // 139-218 m; over that range g changes by < 0.025 mg.
  double latitude_deg = 63.3968001;
  double ellipsoid_height = 138.940;  // [m]
  double gravity = 0.0;  // [m/s^2], computed in main() from the two values above
  // Static turn-on bias pre-calibration from the motors-off window, subtracted
  // from the IMU before preintegration. calib_t1 <= calib_t0 -> auto-detect.
  bool static_calib = true;
  double calib_t0 = 0.0, calib_t1 = 0.0;
  // Earth rate (test option). On: subtract R_nb^T * w_ie^n from the gyro for
  // each sample (R_nb from the current estimate) and from the static gyro mean
  // (R_nb from the static attitude).
  bool earth_rate = false;
  // Initial attitude: identity, or the static attitude (roll/pitch from
  // levelling, yaw from the dual-antenna baseline). The prior sigma is the same
  // for both.
  bool init_attitude_static = false;
  // Experiment options (defaults keep the standard results):
  double lag = 5.0;                 // --lag: smoother lag [s]
  double init_yaw_offset_deg = 0.0; // --init-yaw-offset: rotate the initial
                                    // attitude about the vertical [deg]
  int output_stride = 1;            // --output-stride: write every Nth row
  double start_time = 0.0;          // --start-time: skip the data before [s]
  // --outage t0,len (repeatable): no aiding (GNSS or PARS/UWB) in
  // [t0, t0 + len) [s, data time]; the IMU propagates alone.
  std::vector<std::pair<double, double>> outages;
  bool has_init_state = false;      // --init-state pn,pe,pd,vn,ve,vd,r,p,y
  double init_state[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};  // [m, m/s, deg]
  double init_att_sigma_deg[3] = {0, 0, 0};  // --init-att-sigma; 0 = default
  // Yaw of the dual-antenna baseline (moving base -> rover) in the body frame
  // [deg]. Measured in flight against the estimated attitude: -17.8 deg.
  double baseline_body_yaw_deg = -17.8;
  // Bias prior sigmas. Negative: built-in default (calibration on: gyro 4 deg/h,
  // accel x/y 50 mg, accel z 0.01 m/s^2; off: 0.5 deg/s, accel x/y 50 mg,
  // accel z 0.1 m/s^2).
  // In-flight calibration (option A1, two passes). Pass 1 (CB) estimates the
  // in-flight bias offset as the mean bias estimate over [t_motor + w0,
  // t_motor + w1]. The offset is subtracted from all IMU samples after motor
  // start. A GM bias then reverts to the in-flight value. The horizontal
  // offset is only observable after manoeuvres, thus the default window starts
  // 300 s after motor start (BLEDAR: the first manoeuvres start at ~475 s).
  // Default on. A1 needs the static calibration, thus it also switches
  // --static-calib on.
  bool inflight_calib = true;
  double inflight_w0 = 300.0, inflight_w1 = 1100.0;  // [s] after motor start
  double bias_prior_gyro_degh = -1.0;
  double bias_prior_acc_xy_mg = -1.0;
  double bias_prior_acc_z_mg = -1.0;
  // Inflate the datasheet-true stationary bias sigma, per sensor (1 = true).
  double bias_scaling_acc = 1.0;
  double bias_scaling_gyro = 1.0;
  bool use_music = false;

  // Gauss-Markov bias correlation times [s], independent per channel. GM uses
  // them for decay + PSD; ConstantBias for its Wiener PSD matched to GM at 1 s.
  // PLACEHOLDER defaults
  // pending the consistency/RMSE tau sweep -- the STIM300's true correlation
  // times are long and not resolvable from the 224 s flight-static window, so
  // set these via --bias-tau-{acc,gyro}.
  double bias_tau_acc = 3600.0;
  double bias_tau_gyro = 3600.0;

  // SE_2(3)-only knobs (ignored for --preint se3). Default = Our-full (4th-order
  // series covariance + piecewise constant-body-IMU increment), as in the sim.
  gtsam::SE23CovarianceMethod cov_method = gtsam::SE23CovarianceMethod::Ours;
  gtsam::SE23IncrementModel increment =
      gtsam::SE23IncrementModel::ConstantBodyImu;
  // Legacy (SE3/NavState) increment: false = piecewise constant-body-IMU
  // (default, matches SE_2(3)), true = GTSAM's native NavState::update
  // (global-acc). Ignored for --preint se23.
  bool legacy_use_gtsam_increment = false;
  // GM in-window bias decay (both preints): true = debias step k with
  // exp(-t_k/tau) * b_i (default), false = frozen b_i. Ignored for --bias cb.
  bool gm_decay = true;
  // --preint gtsam: the unmodified GTSAM 4.3 PreintegratedCombinedMeasurements
  // and CombinedImuFactor (SE(3), CB only) instead of the fork's legacy sibling.
  bool use_stock = false;
  // --nu-rot c: velocity rotation compensation added to the IMU data before
  // the preintegration, f <- f + c/2 dt (w x f), i.e. nu_rot = c/2 alpha x nu
  // (Savage). c = 1 for an increment that rotates with the start-of-step
  // attitude (gtsam, se23 simple); 0 for the full increment.
  double nu_rot = 0.0;
  // --imu-decimate N: IMU at 1/N of the data rate, by coning and sculling
  // aggregation of N samples (decimate_imu). GNSS or PARS aiding.
  int imu_decimate = 1;
  // --inflight-offset: fixed in-flight offset (accel [mg] x3, gyro [deg/h] x3)
  // in place of pass 1 of the in-flight calibration.
  bool has_inflight_offset = false;
  double inflight_offset[6] = {0, 0, 0, 0, 0, 0};
  // --export-ekf <prefix>: write the preprocessed IMU, GNSS and PARS data
  // (<prefix>_data.csv) and the initial state and noise (<prefix>_params.csv)
  // for the EKFs, then stop (no smoother run).
  std::string export_ekf;
};

static void print_usage(const char* prog) {
  std::cerr
      << "Usage: " << prog << " [options]\n"
      << "  --preint {se3|se23|gtsam}   state parameterisation (default se3);\n"
      << "                              gtsam = unmodified GTSAM 4.3 (cb only)\n"
      << "  --nu-rot <c>                add c/2 dt (w x f) to f (default 0)\n"
      << "  --imu-decimate <N>          IMU at 1/N rate, coning/sculling\n"
      << "                              aggregation (default 1; gnss or pars)\n"
      << "  --inflight-offset ax,ay,az,gx,gy,gz  fixed in-flight offset\n"
      << "                              [mg, deg/h] in place of pass 1\n"
      << "  --export-ekf <prefix>       write the EKF input files and stop\n"
      << "  --bias   {cb|gm}            bias model (default cb)\n"
      << "  --bias-tau-acc <s>         GM accel-bias correlation time "
         "(default 3600)\n"
      << "  --bias-tau-gyro <s>        GM gyro-bias correlation time "
         "(default 3600); cb uses both for\n"
      << "                             its Wiener PSD matched to GM at 1 s\n"
      << "  --aiding {gnss|pars|uwb}    aiding source (default gnss)\n"
      << "  --gnss-sigma <h,v>          GNSS position sigma [m], N/E and D\n"
      << "                              (default 0.5,1.0)\n"
      << "  --switch-time <s>           pars/uwb: GNSS bootstrap until <s>\n"
      << "                              then switch to pars/uwb (default 400)\n"
      << "  --robust {none|gm|tukey}    robust kernel (default gm)\n"
      << "  --covmethod {brossard|ours|vanloan}  se23 process-noise method\n"
      << "                              (default ours)\n"
      << "  --increment {simple|full}   se23 increment model (default full)\n"
      << "  --legacy-increment {gtsam|full}  se3 increment: gtsam = native\n"
      << "                              NavState::update, full = piecewise\n"
      << "                              constant-body-IMU (default full)\n"
      << "  --gm-decay {on|off}         gm in-window bias decay (default on)\n"
      << "  --base-path <path>          per-sensor CSV folder\n"
      << "  --output-dir <path>         result CSV directory\n"
      << "  --acc-noise-scaling <s|sx,sy,sz>   (default 33)\n"
      << "  --gyro-noise-scaling <s|sx,sy,sz>  (default 100)\n"
      << "  --latitude <deg>            site latitude for local gravity\n"
      << "                              (default 63.3968001)\n"
      << "  --ellipsoid-height <m>      site height above the WGS84 ellipsoid\n"
      << "                              (default 138.940)\n"
      << "  --static-calib {on|off}     subtract static turn-on bias (default on)\n"
      << "  --calib-window <t0,t1>      static window [s] (default: auto,\n"
      << "                              motors-off period before take-off)\n"
      << "  --inflight-calib {on|off}   in-flight bias calibration, two passes\n"
      << "                              (default on; also sets --static-calib on)\n"
      << "  --inflight-window <a,b>     averaging window [s] after motor start\n"
      << "                              (default 300,1100)\n"
      << "  --earth-rate {on|off}       subtract the earth rate from the gyro\n"
      << "                              (default off)\n"
      << "  --init-attitude {identity|static}  initial attitude value\n"
      << "                              (default identity)\n"
      << "  --init-yaw-offset <deg>     add a yaw error to the initial attitude\n"
      << "  --lag <s>                   smoother lag (default 5)\n"
      << "  --output-stride <N>         write every Nth result row (default 1)\n"
      << "  --start-time <s>            start the estimation at this time\n"
      << "  --outage <t0>,<len>         no aiding in [t0, t0+len) s; repeatable\n"
      << "  --init-state pn,pe,pd,vn,ve,vd,roll,pitch,yaw  initial state\n"
      << "                              [m, m/s, deg] (before --init-yaw-offset)\n"
      << "  --init-att-sigma r,p,y      attitude prior sigmas [deg] (default 180)\n"
      << "  --baseline-body-yaw <deg>   dual-antenna baseline yaw in the body\n"
      << "                              frame (default -17.8)\n"
      << "  --bias-prior-gyro <deg/h>   gyro bias prior sigma (default 4 with\n"
      << "                              static calib, 1800 without)\n"
      << "  --bias-prior-acc-xy <mg>    accel x/y bias prior sigma (default 50)\n"
      << "  --bias-prior-acc-z <mg>     accel z bias prior sigma (default 1.02\n"
      << "                              with static calib, 10.2 without)\n"
      << "  --bias-scaling <s>          inflate datasheet bias sigma, acc and\n"
      << "                              gyro alike (default 1)\n"
      << "  --bias-scaling-acc <s>      accel bias sigma only (default 1)\n"
      << "  --bias-scaling-gyro <s>     gyro bias sigma only (default 1)\n"
      << "  --use-music                 use the _root dataset variant\n"
      << "  -h, --help\n";
}

// WGS84 normal gravity [m/s^2] at geodetic latitude lat [rad] and height h [m]
// above the ellipsoid: Somigliana closed form on the ellipsoid, then the
// second-order height correction (NIMA TR8350.2, Eq. 4-1 and 4-3).
static double normal_gravity_wgs84(double lat, double h) {
  const double a = 6378137.0, f = 1.0 / 298.257223563;
  const double ge = 9.7803253359, k = 0.00193185265241;
  const double e2 = 0.00669437999013, m = 0.00344978650684;
  const double s2 = std::sin(lat) * std::sin(lat);
  const double g0 = ge * (1.0 + k * s2) / std::sqrt(1.0 - e2 * s2);
  return g0 * (1.0 - 2.0 / a * (1.0 + f + m - 2.0 * f * s2) * h +
               3.0 * h * h / (a * a));
}

// Earth rotation rate in NED [rad/s] at geodetic latitude lat [deg].
static Eigen::Vector3d earth_rate_ned(double lat_deg) {
  const double we = 7.292115e-5, lat = lat_deg * M_PI / 180.0;
  return Eigen::Vector3d(we * std::cos(lat), 0.0, -we * std::sin(lat));
}

// "s" -> (s, s, s); "sx,sy,sz" -> per axis.
static bool parse_vec3(const std::string& str, Eigen::Vector3d& v) {
  std::stringstream ss(str);
  std::string tok;
  std::vector<double> x;
  while (std::getline(ss, tok, ',')) x.push_back(std::stod(tok));
  if (x.size() == 1) v.setConstant(x[0]);
  else if (x.size() == 3) v << x[0], x[1], x[2];
  else return false;
  return true;
}

static bool parse_args(int argc, char** argv, Options& o) {
  auto need = [&](int i, const char* flag) {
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
    } else if (a == "--preint") {
      if (!need(i, "--preint")) return false;
      std::string v = argv[++i];
      if (v == "se23") o.use_se23 = true;
      else if (v == "se3" || v == "legacy") o.use_se23 = false;
      else if (v == "gtsam") { o.use_se23 = false; o.use_stock = true; }
      else { std::cerr << "Unknown --preint " << v << "\n"; return false; }
    } else if (a == "--nu-rot") {
      if (!need(i, "--nu-rot")) return false;
      o.nu_rot = std::stod(argv[++i]);
    } else if (a == "--imu-decimate") {
      if (!need(i, "--imu-decimate")) return false;
      o.imu_decimate = std::stoi(argv[++i]);
      if (o.imu_decimate < 1) {
        std::cerr << "--imu-decimate expects N >= 1\n";
        return false;
      }
    } else if (a == "--inflight-offset") {
      if (!need(i, "--inflight-offset")) return false;
      double* x = o.inflight_offset;
      if (std::sscanf(argv[++i], "%lf,%lf,%lf,%lf,%lf,%lf", &x[0], &x[1], &x[2],
                      &x[3], &x[4], &x[5]) != 6) {
        std::cerr << "--inflight-offset expects ax,ay,az,gx,gy,gz\n";
        return false;
      }
      o.has_inflight_offset = true;
    } else if (a == "--export-ekf") {
      if (!need(i, "--export-ekf")) return false;
      o.export_ekf = argv[++i];
    } else if (a == "--bias") {
      if (!need(i, "--bias")) return false;
      std::string v = argv[++i];
      if (v == "gm") o.use_gm = true;
      else if (v == "cb") o.use_gm = false;
      else { std::cerr << "Unknown --bias " << v << "\n"; return false; }
    } else if (a == "--bias-tau-acc") {
      if (!need(i, "--bias-tau-acc")) return false;
      o.bias_tau_acc = std::stod(argv[++i]);
    } else if (a == "--bias-tau-gyro") {
      if (!need(i, "--bias-tau-gyro")) return false;
      o.bias_tau_gyro = std::stod(argv[++i]);
    } else if (a == "--aiding") {
      if (!need(i, "--aiding")) return false;
      std::string v = argv[++i];
      if (v == "gnss") o.aiding = Aiding::Gnss;
      else if (v == "pars") o.aiding = Aiding::Pars;
      else if (v == "uwb") o.aiding = Aiding::Uwb;
      else { std::cerr << "Unknown --aiding " << v << "\n"; return false; }
    } else if (a == "--gnss-sigma") {
      if (!need(i, "--gnss-sigma")) return false;
      if (std::sscanf(argv[++i], "%lf,%lf", &o.gnss_sigma_h, &o.gnss_sigma_v) != 2) {
        std::cerr << "--gnss-sigma expects h,v\n";
        return false;
      }
    } else if (a == "--switch-time") {
      if (!need(i, "--switch-time")) return false;
      o.switch_time = std::stod(argv[++i]);
    } else if (a == "--robust") {
      if (!need(i, "--robust")) return false;
      std::string v = argv[++i];
      if (v == "none") o.robust = Robust::None;
      else if (v == "gm") o.robust = Robust::GemanMcClure;
      else if (v == "tukey") o.robust = Robust::Tukey;
      else { std::cerr << "Unknown --robust " << v << "\n"; return false; }
    } else if (a == "--covmethod") {
      if (!need(i, "--covmethod")) return false;
      std::string v = argv[++i];
      if (v == "brossard") o.cov_method = gtsam::SE23CovarianceMethod::Brossard;
      else if (v == "ours") o.cov_method = gtsam::SE23CovarianceMethod::Ours;
      else if (v == "vanloan")
        o.cov_method = gtsam::SE23CovarianceMethod::VanLoan;
      else { std::cerr << "Unknown --covmethod " << v << "\n"; return false; }
    } else if (a == "--increment") {
      if (!need(i, "--increment")) return false;
      std::string v = argv[++i];
      if (v == "simple")
        o.increment = gtsam::SE23IncrementModel::SimpleGlobalAcc;
      else if (v == "full")
        o.increment = gtsam::SE23IncrementModel::ConstantBodyImu;
      else { std::cerr << "Unknown --increment " << v << "\n"; return false; }
    } else if (a == "--legacy-increment") {
      if (!need(i, "--legacy-increment")) return false;
      std::string v = argv[++i];
      if (v == "full") o.legacy_use_gtsam_increment = false;
      else if (v == "gtsam") o.legacy_use_gtsam_increment = true;
      else {
        std::cerr << "Unknown --legacy-increment " << v << "\n";
        return false;
      }
    } else if (a == "--gm-decay") {
      if (!need(i, "--gm-decay")) return false;
      std::string v = argv[++i];
      if (v == "on") o.gm_decay = true;
      else if (v == "off") o.gm_decay = false;
      else { std::cerr << "Unknown --gm-decay " << v << "\n"; return false; }
    } else if (a == "--base-path") {
      if (!need(i, "--base-path")) return false;
      o.base_path = argv[++i];
    } else if (a == "--output-dir") {
      if (!need(i, "--output-dir")) return false;
      o.output_dir = argv[++i];
      if (!o.output_dir.empty() && o.output_dir.back() != '/')
        o.output_dir.push_back('/');
    } else if (a == "--acc-noise-scaling") {
      if (!need(i, "--acc-noise-scaling")) return false;
      if (!parse_vec3(argv[++i], o.acc_noise_scaling)) {
        std::cerr << "--acc-noise-scaling expects s or sx,sy,sz\n";
        return false;
      }
    } else if (a == "--gyro-noise-scaling") {
      if (!need(i, "--gyro-noise-scaling")) return false;
      if (!parse_vec3(argv[++i], o.gyro_noise_scaling)) {
        std::cerr << "--gyro-noise-scaling expects s or sx,sy,sz\n";
        return false;
      }
    } else if (a == "--latitude") {
      if (!need(i, "--latitude")) return false;
      o.latitude_deg = std::stod(argv[++i]);
    } else if (a == "--ellipsoid-height") {
      if (!need(i, "--ellipsoid-height")) return false;
      o.ellipsoid_height = std::stod(argv[++i]);
    } else if (a == "--static-calib") {
      if (!need(i, "--static-calib")) return false;
      std::string v = argv[++i];
      if (v == "on") o.static_calib = true;
      else if (v == "off") o.static_calib = false;
      else { std::cerr << "Unknown --static-calib " << v << "\n"; return false; }
    } else if (a == "--inflight-calib") {
      if (!need(i, "--inflight-calib")) return false;
      std::string v = argv[++i];
      if (v == "on") o.inflight_calib = true;
      else if (v == "off") o.inflight_calib = false;
      else { std::cerr << "Unknown --inflight-calib " << v << "\n"; return false; }
    } else if (a == "--inflight-window") {
      if (!need(i, "--inflight-window")) return false;
      if (std::sscanf(argv[++i], "%lf,%lf", &o.inflight_w0, &o.inflight_w1) != 2) {
        std::cerr << "--inflight-window expects a,b\n";
        return false;
      }
    } else if (a == "--earth-rate") {
      if (!need(i, "--earth-rate")) return false;
      std::string v = argv[++i];
      if (v == "on") o.earth_rate = true;
      else if (v == "off") o.earth_rate = false;
      else { std::cerr << "Unknown --earth-rate " << v << "\n"; return false; }
    } else if (a == "--init-yaw-offset") {
      if (!need(i, "--init-yaw-offset")) return false;
      o.init_yaw_offset_deg = std::stod(argv[++i]);
    } else if (a == "--start-time") {
      if (!need(i, "--start-time")) return false;
      o.start_time = std::stod(argv[++i]);
    } else if (a == "--outage") {
      if (!need(i, "--outage")) return false;
      double t0 = 0.0, len = 0.0;
      if (std::sscanf(argv[++i], "%lf,%lf", &t0, &len) != 2 || len <= 0.0) {
        std::cerr << "--outage expects t0,len [s] with len > 0\n";
        return false;
      }
      o.outages.emplace_back(t0, len);
    } else if (a == "--init-state") {
      if (!need(i, "--init-state")) return false;
      double* x = o.init_state;
      if (std::sscanf(argv[++i], "%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf", &x[0],
                      &x[1], &x[2], &x[3], &x[4], &x[5], &x[6], &x[7],
                      &x[8]) != 9) {
        std::cerr << "--init-state expects 9 comma-separated values\n";
        return false;
      }
      o.has_init_state = true;
    } else if (a == "--init-att-sigma") {
      if (!need(i, "--init-att-sigma")) return false;
      double* x = o.init_att_sigma_deg;
      if (std::sscanf(argv[++i], "%lf,%lf,%lf", &x[0], &x[1], &x[2]) != 3) {
        std::cerr << "--init-att-sigma expects r,p,y [deg]\n";
        return false;
      }
    } else if (a == "--lag") {
      if (!need(i, "--lag")) return false;
      o.lag = std::stod(argv[++i]);
    } else if (a == "--output-stride") {
      if (!need(i, "--output-stride")) return false;
      o.output_stride = std::max(1, std::stoi(argv[++i]));
    } else if (a == "--init-attitude") {
      if (!need(i, "--init-attitude")) return false;
      std::string v = argv[++i];
      if (v == "static") o.init_attitude_static = true;
      else if (v == "identity") o.init_attitude_static = false;
      else { std::cerr << "Unknown --init-attitude " << v << "\n"; return false; }
    } else if (a == "--baseline-body-yaw") {
      if (!need(i, "--baseline-body-yaw")) return false;
      o.baseline_body_yaw_deg = std::stod(argv[++i]);
    } else if (a == "--bias-prior-gyro") {
      if (!need(i, "--bias-prior-gyro")) return false;
      o.bias_prior_gyro_degh = std::stod(argv[++i]);
    } else if (a == "--bias-prior-acc-xy") {
      if (!need(i, "--bias-prior-acc-xy")) return false;
      o.bias_prior_acc_xy_mg = std::stod(argv[++i]);
    } else if (a == "--bias-prior-acc-z") {
      if (!need(i, "--bias-prior-acc-z")) return false;
      o.bias_prior_acc_z_mg = std::stod(argv[++i]);
    } else if (a == "--calib-window") {
      if (!need(i, "--calib-window")) return false;
      if (std::sscanf(argv[++i], "%lf,%lf", &o.calib_t0, &o.calib_t1) != 2) {
        std::cerr << "--calib-window expects t0,t1\n";
        return false;
      }
    } else if (a == "--bias-scaling") {
      if (!need(i, "--bias-scaling")) return false;
      o.bias_scaling_acc = o.bias_scaling_gyro = std::stod(argv[++i]);
    } else if (a == "--bias-scaling-acc") {
      if (!need(i, "--bias-scaling-acc")) return false;
      o.bias_scaling_acc = std::stod(argv[++i]);
    } else if (a == "--bias-scaling-gyro") {
      if (!need(i, "--bias-scaling-gyro")) return false;
      o.bias_scaling_gyro = std::stod(argv[++i]);
    } else if (a == "--use-music") {
      o.use_music = true;
    } else {
      std::cerr << "Unknown arg: " << a << "\n";
      print_usage(argv[0]);
      return false;
    }
  }
  return true;
}

// ============================================================================
// CSV helpers
// ============================================================================

namespace {

std::string join(const std::string& folder, const std::string& file) {
  if (folder.empty()) return file;
  if (folder.back() == '/' || folder.back() == '\\') return folder + file;
  return folder + "/" + file;
}

std::vector<std::vector<double>> read_csv(const std::string& path) {
  std::ifstream f(path);
  std::vector<std::vector<double>> rows;
  if (!f) {
    std::cerr << "Could not open " << path << "\n";
    return rows;
  }
  std::string line;
  std::getline(f, line);  // header
  while (std::getline(f, line)) {
    if (line.empty()) continue;
    std::stringstream ss(line);
    std::string cell;
    std::vector<double> r;
    while (std::getline(ss, cell, ',')) {
      try {
        r.push_back(std::stod(cell));
      } catch (...) {
        r.push_back(0.0);
      }
    }
    rows.push_back(std::move(r));
  }
  return rows;
}

gtsam::SharedNoiseModel wrap_robust(const gtsam::SharedNoiseModel& base,
                                    Robust r, double k) {
  switch (r) {
    case Robust::None:
      return base;
    case Robust::GemanMcClure:
      return gtsam::noiseModel::Robust::Create(
          gtsam::noiseModel::mEstimator::GemanMcClure::Create(k), base);
    case Robust::Tukey:
      return gtsam::noiseModel::Robust::Create(
          gtsam::noiseModel::mEstimator::Tukey::Create(k), base);
  }
  return base;
}

}  // namespace

// ============================================================================
// Data
// ============================================================================

struct Data {
  std::vector<double> t;
  std::vector<Eigen::Vector3d> f_m, w_m;
  std::vector<int> rtk_idx;
  std::vector<Eigen::Vector3d> z_rtk;  // RTK position (NED)
  // Dual-antenna baseline vector, moving base -> rover (NED) [m]; zero if none.
  std::vector<Eigen::Vector3d> baseline;
  // Static attitude from static_calibrate() (levelling + baseline yaw).
  bool have_R_static = false;
  double t_motor = 0.0;  // motor start [s], from static_calibrate()
  gtsam::Rot3 R_static;
  std::vector<int> df_idx;
  std::vector<double> df_azi, df_ele;
  std::vector<int> cs_idx;
  std::vector<double> cs_range;
  static constexpr int NUM_UWB = 5;
  std::array<std::vector<int>, NUM_UWB> uwb_idx;
  std::array<std::vector<double>, NUM_UWB> uwb_range;
};

static std::optional<Data> load_data(const std::string& base_path);

// Static turn-on bias pre-calibration. Averages the IMU over a motors-off
// window and subtracts the result from every sample, so the bias states only
// model the in-run residual (a GM bias then reverts to the calibrated value):
//   gyro : full static mean (this also removes the earth rate at the static
//          heading -- earth rate is not modelled)
//   accel: only the part along the measured gravity direction,
//          (|f_mean| - g) * f_mean / |f_mean|. Horizontal accel bias is
//          indistinguishable from tilt when static, so it is left to the filter.
// Window: [t0, t1] if t1 > t0, else auto -- from the start until 5 s before the
// first 1 s block whose gyro std exceeds 5x the median of the first 30 blocks.
static bool static_calibrate(Data& d, double g, double t0, double t1,
                             const Eigen::Vector3d& w_ie_n, bool earth_rate,
                             double baseline_body_yaw) {
  const size_t N = d.t.size();
  if (!(t1 > t0)) {
    std::vector<double> sd;
    std::vector<size_t> start;
    for (size_t i = 0; i < N;) {
      Eigen::Vector3d s = Eigen::Vector3d::Zero(), s2 = Eigen::Vector3d::Zero();
      size_t j = i;
      for (; j < N && d.t[j] < d.t[i] + 1.0; ++j) {
        s += d.w_m[j];
        s2 += d.w_m[j].cwiseAbs2();
      }
      const double n = static_cast<double>(j - i);
      sd.push_back(std::sqrt((s2 / n - (s / n).cwiseAbs2()).sum()));
      start.push_back(i);
      i = j;
    }
    if (sd.size() < 40) {
      std::cerr << "static_calibrate: record too short to auto-detect\n";
      return false;
    }
    std::vector<double> head(sd.begin(), sd.begin() + 30);
    std::nth_element(head.begin(), head.begin() + 15, head.end());
    const double thr = 5.0 * head[15];
    size_t k = 0;
    while (k < sd.size() && sd[k] <= thr) ++k;
    t0 = d.t.front();
    t1 = (k < sd.size() ? d.t[start[k]] : d.t.back()) - 5.0;
  }
  d.t_motor = t1 + 5.0;  // auto: detected motor start; else end of window + 5 s
  Eigen::Vector3d fs = Eigen::Vector3d::Zero(), ws = Eigen::Vector3d::Zero();
  Eigen::Vector3d bs = Eigen::Vector3d::Zero();
  size_t n = 0, nb = 0;
  for (size_t i = 0; i < N; ++i)
    if (d.t[i] >= t0 && d.t[i] <= t1) {
      fs += d.f_m[i];
      ws += d.w_m[i];
      ++n;
      if (d.baseline[i].norm() > 0.0) {
        bs += d.baseline[i];
        ++nb;
      }
    }
  if (t1 - t0 < 30.0 || n == 0) {
    std::cerr << "static_calibrate: static window [" << t0 << ", " << t1
              << "] s is shorter than 30 s\n";
    return false;
  }
  fs /= static_cast<double>(n);
  ws /= static_cast<double>(n);
  // Static attitude: roll/pitch from levelling (f_b = -R^T g_n), yaw from the
  // dual-antenna baseline (yaw_n(baseline) - yaw_b(baseline)).
  const double roll = std::atan2(-fs(1), -fs(2));
  const double pitch = std::atan2(fs(0), std::hypot(fs(1), fs(2)));
  double yaw = 0.0;
  if (nb > 0) {
    bs /= static_cast<double>(nb);
    yaw = std::atan2(bs(1), bs(0)) - baseline_body_yaw;
  } else {
    std::cerr << "static_calibrate: no baseline in the static window, yaw = 0\n";
  }
  d.R_static = gtsam::Rot3::Ypr(yaw, pitch, roll);
  d.have_R_static = true;
  // Gyro bias: static mean, without the earth rate if it is modelled.
  const Eigen::Vector3d w_ie_b = d.R_static.unrotate(w_ie_n);
  const Eigen::Vector3d b_g = earth_rate ? Eigen::Vector3d(ws - w_ie_b) : ws;
  const Eigen::Vector3d b_a = (fs.norm() - g) * fs.normalized();
  for (size_t i = 0; i < N; ++i) {
    d.f_m[i] -= b_a;
    d.w_m[i] -= b_g;
  }
  const double r2dh = 180.0 / M_PI * 3600.0, mg = 9.80665e-3;
  printf("Static calib: window %.1f..%.1f s | |f| %.5f vs g %.5f\n", t0, t1,
         fs.norm(), g);
  printf("  gyro  bias [deg/h] = [%.2f %.2f %.2f]\n", b_g(0) * r2dh,
         b_g(1) * r2dh, b_g(2) * r2dh);
  printf("  accel bias [mg]    = [%.3f %.3f %.3f] (along gravity only)\n",
         b_a(0) / mg, b_a(1) / mg, b_a(2) / mg);
  printf("  static attitude [deg] roll %.2f pitch %.2f yaw %.2f (baseline n=%zu)\n",
         roll * 180 / M_PI, pitch * 180 / M_PI, yaw * 180 / M_PI, nb);
  if (earth_rate)
    printf("  earth rate removed [deg/h] = [%.2f %.2f %.2f]\n", w_ie_b(0) * r2dh,
           w_ie_b(1) * r2dh, w_ie_b(2) * r2dh);
  return true;
}

static std::optional<Data> load_data(const std::string& base_path) {
  Data d;
  for (const auto& r : read_csv(join(base_path, "time.csv")))
    if (!r.empty()) d.t.push_back(r[0]);
  if (d.t.empty()) {
    std::cerr << "Empty time.csv at " << base_path << "\n";
    return std::nullopt;
  }
  const size_t N = d.t.size();

  auto imu = read_csv(join(base_path, "imu.csv"));
  d.f_m.resize(N, Eigen::Vector3d::Zero());
  d.w_m.resize(N, Eigen::Vector3d::Zero());
  for (size_t i = 0; i < std::min(N, imu.size()); ++i)
    if (imu[i].size() >= 7) {
      d.f_m[i] << imu[i][1], imu[i][2], imu[i][3];
      d.w_m[i] << imu[i][4], imu[i][5], imu[i][6];
    }

  d.rtk_idx.assign(N, 0);
  d.z_rtk.assign(N, Eigen::Vector3d::Zero());
  auto rtk = read_csv(join(base_path, "rtk.csv"));
  d.baseline.assign(N, Eigen::Vector3d::Zero());
  for (size_t i = 0; i < std::min(N, rtk.size()); ++i) {
    if (rtk[i].size() >= 4 && rtk[i][0] != 0.0) {
      d.rtk_idx[i] = 1;
      d.z_rtk[i] << rtk[i][1], rtk[i][2], rtk[i][3];
    }
    if (rtk[i].size() >= 7) d.baseline[i] << rtk[i][4], rtk[i][5], rtk[i][6];
  }

  d.df_idx.assign(N, 0);
  d.df_azi.assign(N, 0.0);
  d.df_ele.assign(N, 0.0);
  auto df = read_csv(join(base_path, "df.csv"));
  for (size_t i = 0; i < std::min(N, df.size()); ++i)
    if (df[i].size() >= 3 && df[i][0] != 0.0) {
      d.df_idx[i] = 1;
      d.df_azi[i] = df[i][1];
      d.df_ele[i] = df[i][2];
    }

  d.cs_idx.assign(N, 0);
  d.cs_range.assign(N, 0.0);
  auto cs = read_csv(join(base_path, "cs.csv"));
  for (size_t i = 0; i < std::min(N, cs.size()); ++i)
    if (cs[i].size() >= 2 && cs[i][0] != 0.0) {
      d.cs_idx[i] = 1;
      d.cs_range[i] = cs[i][1];
    }

  for (int u = 0; u < Data::NUM_UWB; ++u) {
    d.uwb_idx[u].assign(N, 0);
    d.uwb_range[u].assign(N, 0.0);
    auto uwb =
        read_csv(join(base_path, "uwb" + std::to_string(u + 1) + ".csv"));
    for (size_t i = 0; i < std::min(N, uwb.size()); ++i)
      if (uwb[i].size() >= 2 && uwb[i][0] != 0.0) {
        d.uwb_idx[u][i] = 1;
        d.uwb_range[u][i] = uwb[i][1];
      }
  }
  return d;
}

// --imu-decimate: IMU at 1/n of the data rate. New sample j spans the data
// samples (j-1)n+1 .. jn. Angle and velocity increments with the coning term
// beta and the sculling term nu_scul (Savage 1998, Algorithm 2; as
// coning_sculling in run_takeoff_mems_simulation.m): w = (alpha + beta)/T and
// f = (nu + nu_scul)/T, nu_rot = 0. An RTK sample in the block goes to the
// block end (time shift below n data samples); so do the DF and CS samples
// (PARS). The UWB data are not kept.
static void decimate_imu(Data& d, int n) {
  const size_t N = d.t.size(), M = (N - 1) / n + 1;
  std::vector<double> t(M);
  std::vector<Eigen::Vector3d> f(M), w(M), z(M, Eigen::Vector3d::Zero()),
      bl(M, Eigen::Vector3d::Zero());
  std::vector<int> rtk(M, 0), df(M, 0), cs(M, 0);
  std::vector<double> azi(M, 0.0), ele(M, 0.0), rng(M, 0.0);
  t[0] = d.t[0];
  f[0] = d.f_m[0];
  w[0] = d.w_m[0];
  rtk[0] = d.rtk_idx[0];
  z[0] = d.z_rtk[0];
  bl[0] = d.baseline[0];
  Eigen::Vector3d da_prev = Eigen::Vector3d::Zero(), dv_prev = Eigen::Vector3d::Zero();
  for (size_t j = 1; j < M; ++j) {
    Eigen::Vector3d a = Eigen::Vector3d::Zero(), v = Eigen::Vector3d::Zero();
    Eigen::Vector3d beta = Eigen::Vector3d::Zero(), scul = Eigen::Vector3d::Zero();
    for (size_t i = (j - 1) * n + 1; i <= j * n; ++i) {
      const double dt = d.t[i] - d.t[i - 1];
      const Eigen::Vector3d da = dt * d.w_m[i], dv = dt * d.f_m[i];
      const Eigen::Vector3d a_prev = a, v_prev = v;
      a += da;
      v += dv;
      beta += 0.5 * (a_prev + da_prev / 6.0).cross(da);
      scul += 0.5 * ((a_prev + da_prev / 6.0).cross(dv) +
                     (v_prev + dv_prev / 6.0).cross(da));
      da_prev = da;
      dv_prev = dv;
      if (d.rtk_idx[i]) {
        rtk[j] = 1;
        z[j] = d.z_rtk[i];
      }
      if (d.baseline[i].norm() > 0.0) bl[j] = d.baseline[i];
      if (d.df_idx[i]) {
        df[j] = 1;
        azi[j] = d.df_azi[i];
        ele[j] = d.df_ele[i];
      }
      if (d.cs_idx[i]) {
        cs[j] = 1;
        rng[j] = d.cs_range[i];
      }
    }
    t[j] = d.t[j * n];
    const double T = t[j] - d.t[(j - 1) * n];
    w[j] = (a + beta) / T;
    f[j] = (v + scul) / T;
  }
  d.t = t;
  d.f_m = f;
  d.w_m = w;
  d.rtk_idx = rtk;
  d.z_rtk = z;
  d.baseline = bl;
  d.df_idx = df;
  d.df_azi = azi;
  d.df_ele = ele;
  d.cs_idx = cs;
  d.cs_range = rng;
  for (int u = 0; u < Data::NUM_UWB; ++u) {
    d.uwb_idx[u].assign(M, 0);
    d.uwb_range[u].assign(M, 0.0);
  }
  printf("IMU decimation: %d -> %zu samples (1/%d), coning/sculling\n",
         static_cast<int>(N), M, n);
}

// ============================================================================
// GPS factor on ExtendedPose3 (position-only)
// ============================================================================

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

// Linear interpolation of the RTK position (truth) to an arbitrary time.
static Eigen::Vector3d interp_rtk(const std::vector<double>& rt,
                                  const std::vector<Eigen::Vector3d>& rp,
                                  double tq) {
  if (rt.empty()) return Eigen::Vector3d::Zero();
  if (tq <= rt.front()) return rp.front();
  if (tq >= rt.back()) return rp.back();
  auto it = std::upper_bound(rt.begin(), rt.end(), tq);
  size_t j = static_cast<size_t>(it - rt.begin());
  double a = (tq - rt[j - 1]) / (rt[j] - rt[j - 1]);
  return (1.0 - a) * rp[j - 1] + a * rp[j];
}

// ============================================================================
// Estimation (templated on bias + preintegrator family)
// ============================================================================

// bias_log: if not null, log (t, bias) after each update and write no output
// (pass 1 of the in-flight calibration).
// Stock: the unmodified GTSAM 4.3 PreintegratedCombinedMeasurements and
// CombinedImuFactor (ConstantBias) instead of the fork's legacy sibling.
template <class BIAS, bool UseSE23, bool Stock = false>
void run_estimation(
    const Data& d, const Options& opts,
    std::vector<std::pair<double, gtsam::Vector6>>* bias_log = nullptr) {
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
  using StateType = std::conditional_t<UseSE23, gtsam::Se23,
                                       gtsam::NavState>;
  using PoseParam = std::conditional_t<UseSE23, gtsam::Se23,
                                       gtsam::Pose3>;

  // --- IMU noise ---
  const double g0 = 9.80665;
  const double vrw = 0.07, arw = 0.15;

  // GM bias correlation times [s], INDEPENDENT per channel
  // (--bias-tau-{acc,gyro}). Used by BOTH bias models: GM for its decay and
  // driving PSD, Wiener (ConstantBias) for the PSD matched to GM at t_eval.
  constexpr bool kIsGM = std::is_same_v<BIAS, gtsam::imuBias::GaussMarkovBias>;
  const double T_acc = opts.bias_tau_acc;
  const double T_ars = opts.bias_tau_gyro;

  // Stationary bias variance from the STIM300 datasheet Allan floor:
  //   B = ASD_min / 0.664 ,  sigma_b^2 = 2 * B^2 * ln(2) / pi   (bias instab.).
  // ASD_min: gyro 0.325 deg/h (Fig 6-5), accel 0.04 mg (Fig 6-13, 10g unit).
  const double mg = g0 * 1e-3;
  const Eigen::Vector3d w_ie_n = earth_rate_ned(opts.latitude_deg);  // [rad/s]
  const double B_gyro = 0.325 / 0.664;  // deg/h
  const double B_acc = 0.04 / 0.664;    // mg
  const double sig2_bg = 2.0 * B_gyro * B_gyro * std::log(2.0) / M_PI *
                         std::pow(deg2rad(1.0 / 3600.0), 2.0);  // (rad/s)^2
  const double sig2_ba = 2.0 * B_acc * B_acc * std::log(2.0) / M_PI *
                         (mg * mg);  // (m/s^2)^2

  const gtsam::Vector3 sig_v = opts.acc_noise_scaling * (vrw / 60.0);
  const gtsam::Vector3 sig_o =
      opts.gyro_noise_scaling * ((arw / 60.0) * deg2rad(1.0));
  // Stationary variance P_inf = sigma^2; bias_scaling_{acc,gyro} inflate the
  // stationary sigma per sensor (so variance scales by scaling^2). With the
  // datasheet sigma above, the physically-true run is --bias-scaling 1.
  const double P_inf_v = std::pow(opts.bias_scaling_acc, 2.0) * sig2_ba;
  const double P_inf_o = std::pow(opts.bias_scaling_gyro, 2.0) * sig2_bg;
  // Driving PSD. GM: q = 2 P_inf / tau. Wiener (ConstantBias): the PSD whose
  // t_eval-integral equals the GM variance at t_eval, so both bias models
  // share the same covariance at t = t_eval seconds (as in the simulator).
  const double t_eval = 1.0;
  const double q_b_v =
      kIsGM ? (2.0 / T_acc) * P_inf_v
            : P_inf_v * (1.0 - std::exp(-2.0 * t_eval / T_acc)) / t_eval;
  const double q_b_o =
      kIsGM ? (2.0 / T_ars) * P_inf_o
            : P_inf_o * (1.0 - std::exp(-2.0 * t_eval / T_ars)) / t_eval;

  auto p = Params::MakeSharedD(opts.gravity);
  p->accelerometerCovariance = gtsam::Matrix3(sig_v.cwiseAbs2().asDiagonal());
  p->gyroscopeCovariance = gtsam::Matrix3(sig_o.cwiseAbs2().asDiagonal());
  p->integrationCovariance = gtsam::I_3x3 * 1e-40;
  p->biasAccCovariance = gtsam::I_3x3 * q_b_v;
  p->biasOmegaCovariance = gtsam::I_3x3 * q_b_o;

  // --- Measurement noise ---
  gtsam::Matrix3 R_GNSS_pos = gtsam::I_3x3;
  R_GNSS_pos(0, 0) = opts.gnss_sigma_h * opts.gnss_sigma_h;
  R_GNSS_pos(1, 1) = opts.gnss_sigma_h * opts.gnss_sigma_h;
  R_GNSS_pos(2, 2) = opts.gnss_sigma_v * opts.gnss_sigma_v;
  auto gnss_noise = gtsam::noiseModel::Diagonal::Variances(R_GNSS_pos.diagonal());

  const double pars_sig_az = deg2rad(5.0), pars_sig_el = deg2rad(5.0),
               pars_sig_ra = 3.5;
  auto pars_azi_base = gtsam::noiseModel::Isotropic::Sigma(1, pars_sig_az);
  auto pars_ele_base = gtsam::noiseModel::Isotropic::Sigma(1, pars_sig_el);
  auto pars_range_base = gtsam::noiseModel::Isotropic::Sigma(1, pars_sig_ra);
  auto uwb_base = gtsam::noiseModel::Isotropic::Sigma(1, 1.5);

  const double k_az = (opts.robust == Robust::Tukey) ? 4.6851 : 0.9;
  const double k_el = (opts.robust == Robust::Tukey) ? 4.6851 : 3.0;
  const double k_ra = (opts.robust == Robust::Tukey) ? 4.6851 : 0.9;
  const double k_uwb = (opts.robust == Robust::Tukey) ? 4.6851 : 0.9;
  auto pars_azi_noise = wrap_robust(pars_azi_base, opts.robust, k_az);
  auto pars_ele_noise = wrap_robust(pars_ele_base, opts.robust, k_el);
  auto pars_range_noise = wrap_robust(pars_range_base, opts.robust, k_ra);
  auto uwb_noise = wrap_robust(uwb_base, opts.robust, k_uwb);

  // --- PARS / radio geometry (NED <- radio) ---
  Eigen::Matrix3d R_rn;
  R_rn << -0.0369, 0.1402, -0.9894, -0.0456, -0.9893, -0.1384, -0.9983, 0.0401,
      0.0429;
  Eigen::Vector3d t_rn(-0.0519, -0.0820, 0.0492);
  if (opts.use_music) {
    R_rn << -0.0369, 0.1382, -0.9897, -0.0446, -0.9896, -0.1366, -0.9983,
        0.0391, 0.0426;
    t_rn << -0.0380, -0.1358, 0.0471;
  }

  const std::array<gtsam::Point3, Data::NUM_UWB> uwb_anchors = {
      gtsam::Point3(0.000, 0.000, -0.000),
      gtsam::Point3(-13.020, 11.667, 0.228),
      gtsam::Point3(-29.094, 7.693, 0.603),
      gtsam::Point3(-19.017, -28.132, 0.675),
      gtsam::Point3(0.000, -23.243, 0.233)};

  // --- Initial state ---
  gtsam::Rot3 R0 = (opts.init_attitude_static && d.have_R_static)
                       ? d.R_static
                       : gtsam::Rot3::Identity();
  gtsam::Point3 p0 = gtsam::Point3::Zero();
  gtsam::Vector3 v0 = gtsam::Vector3::Zero();
  if (opts.has_init_state) {  // experiment: initial state at --start-time
    const double* x = opts.init_state;
    p0 = gtsam::Point3(x[0], x[1], x[2]);
    v0 = gtsam::Vector3(x[3], x[4], x[5]);
    R0 = gtsam::Rot3::Ypr(deg2rad(x[8]), deg2rad(x[7]), deg2rad(x[6]));
  }
  // Experiment: initial yaw error (rotation about the NED down axis).
  R0 = gtsam::Rot3::Yaw(deg2rad(opts.init_yaw_offset_deg)) * R0;
  gtsam::Pose3 pose0(R0, p0);
  const double A_pos = 2.5, A_vel = 0.5, A_pos_z = 5.0;
  double A_att_rp = deg2rad(180.0), A_att_p = A_att_rp, A_yaw = deg2rad(180.0);
  if (opts.init_att_sigma_deg[0] > 0.0) {
    A_att_rp = deg2rad(opts.init_att_sigma_deg[0]);
    A_att_p = deg2rad(opts.init_att_sigma_deg[1]);
    A_yaw = deg2rad(opts.init_att_sigma_deg[2]);
  }
  // First sample of the estimation (--start-time); 0 = all data.
  size_t i0 = 0;
  while (opts.start_time > 0.0 && i0 + 1 < d.t.size() &&
         d.t[i0] < opts.start_time)
    ++i0;
  const double t0_key = (i0 > 0) ? d.t[i0] : 0.0;
  // Bias prior. Without static calibration it must cover the full turn-on
  // bias (~6 mg, ~200 deg/h). With calibration only the in-run residual
  // remains: gyro at most ~4 deg/h (datasheet), accel z < 1 mg (1 mg prior).
  // Accel x/y: 50 mg (equal to a ~3 deg tilt). Levelling cannot separate tilt
  // and horizontal bias in the static f (~48 mg), and y steps ~13 mg at
  // take-off. The bias process noise is small, so this prior limits the bias
  // for the full flight. 50 mg improved the GNSS-outage RMSE by ~60% against
  // 10 mg. The flags override the defaults (mg and deg/h).
  const double A_acc_bias_xy =
      opts.bias_prior_acc_xy_mg >= 0 ? opts.bias_prior_acc_xy_mg * mg
                                     : 50.0 * mg;
  const double A_acc_bias_z = opts.bias_prior_acc_z_mg >= 0
                                  ? opts.bias_prior_acc_z_mg * mg
                                  : (opts.static_calib ? 0.01 : 0.1);
  const double A_gyro_bias =
      opts.bias_prior_gyro_degh >= 0
          ? deg2rad(opts.bias_prior_gyro_degh / 3600.0)
          : (opts.static_calib ? deg2rad(4.0 / 3600.0) : deg2rad(0.5));

  BIAS prior_bias;
  if constexpr (std::is_same_v<BIAS, gtsam::imuBias::GaussMarkovBias>) {
    prior_bias = gtsam::imuBias::GaussMarkovBias(
        gtsam::Vector3::Zero(), gtsam::Vector3::Zero(), T_acc, T_ars);
  }
  auto bias_noise = gtsam::noiseModel::Diagonal::Sigmas(
      (gtsam::Vector(6) << A_acc_bias_xy, A_acc_bias_xy, A_acc_bias_z,
       A_gyro_bias, A_gyro_bias, A_gyro_bias)
          .finished());

  // --- EKF input export (--export-ekf): the IMU after calibration and
  // decimation (no nu_rot), the GNSS and PARS data with the handover and
  // outage gates of the smoother, the initial state, the noise and the PARS
  // geometry of this smoother. No smoother run.
  if (!opts.export_ekf.empty() && !bias_log) {
    if (opts.aiding == Aiding::Uwb || opts.earth_rate || i0 != 0) {
      std::cerr << "--export-ekf needs --aiding gnss or pars, no earth rate "
                   "and no --start-time\n";
      return;
    }
    std::ofstream fd(opts.export_ekf + "_data.csv");
    fd << "t,fx,fy,fz,wx,wy,wz,gnss,zn,ze,zd,df,azi,ele,cs,range\n";
    for (size_t i = 0; i < d.t.size(); ++i) {
      const bool pars = opts.aiding == Aiding::Pars &&
                        d.t[i] - d.t[0] >= opts.switch_time;
      bool use = !pars && d.rtk_idx[i] != 0;
      bool use_df = pars && d.df_idx[i] != 0, use_cs = pars && d.cs_idx[i] != 0;
      for (const auto& [t0, len] : opts.outages)
        if (d.t[i] >= t0 && d.t[i] < t0 + len) use = use_df = use_cs = false;
      char buf[512];
      if (d.rtk_idx[i])
        snprintf(buf, sizeof(buf),
                 "%.9f,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%d,%.6f,%.6f,%.6f\n",
                 d.t[i], d.f_m[i].x(), d.f_m[i].y(), d.f_m[i].z(), d.w_m[i].x(),
                 d.w_m[i].y(), d.w_m[i].z(), use ? 1 : 0, d.z_rtk[i].x(),
                 d.z_rtk[i].y(), d.z_rtk[i].z());
      else
        snprintf(buf, sizeof(buf),
                 "%.9f,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,0,NaN,NaN,NaN\n",
                 d.t[i], d.f_m[i].x(), d.f_m[i].y(), d.f_m[i].z(), d.w_m[i].x(),
                 d.w_m[i].y(), d.w_m[i].z());
      std::string row(buf);
      row.pop_back();  // newline
      snprintf(buf, sizeof(buf), ",%d,%.9f,%.9f,%d,%.6f\n", use_df ? 1 : 0,
               d.df_azi[i], d.df_ele[i], use_cs ? 1 : 0, d.cs_range[i]);
      fd << row << buf;
    }
    const gtsam::Quaternion q0 = R0.toQuaternion();
    std::ofstream fp(opts.export_ekf + "_params.csv");
    fp << "g,qw,qx,qy,qz,pn,pe,pd,vn,ve,vd,sig_att_r,sig_att_p,sig_att_y,"
          "sig_vel,sig_pos_h,sig_pos_d,sig_ba_xy,sig_ba_z,sig_bg,"
          "sig_v_x,sig_v_y,sig_v_z,sig_o_x,sig_o_y,sig_o_z,q_ba,q_bg,"
          "gnss_h,gnss_v,r11,r12,r13,r21,r22,r23,r31,r32,r33,tn,te,td,"
          "sig_az,sig_el,sig_ra,k_nt\n";
    char buf[1024];
    snprintf(buf, sizeof(buf),
             "%.9f,%.15f,%.15f,%.15f,%.15f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,"
             "%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,"
             "%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.12e,%.6f,%.6f\n",
             opts.gravity, q0.w(), q0.x(), q0.y(), q0.z(), p0.x(), p0.y(),
             p0.z(), v0.x(), v0.y(), v0.z(), A_att_rp, A_att_p, A_yaw, A_vel,
             A_pos, A_pos_z, A_acc_bias_xy, A_acc_bias_z, A_gyro_bias, sig_v(0),
             sig_v(1), sig_v(2), sig_o(0), sig_o(1), sig_o(2), q_b_v, q_b_o,
             opts.gnss_sigma_h, opts.gnss_sigma_v);
    std::string prow(buf);
    prow.pop_back();  // newline
    // PARS: NED <- radio rotation (row major) and origin, the sigmas of the
    // PARS factors, and the natural-test threshold of the EKFs (chi-square,
    // 1 dof, 95 %).
    snprintf(buf, sizeof(buf),
             ",%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,"
             "%.12e,%.12e,%.12e,%.4f\n",
             R_rn(0, 0), R_rn(0, 1), R_rn(0, 2), R_rn(1, 0), R_rn(1, 1),
             R_rn(1, 2), R_rn(2, 0), R_rn(2, 1), R_rn(2, 2), t_rn.x(), t_rn.y(),
             t_rn.z(), pars_sig_az, pars_sig_el, pars_sig_ra, 3.841);
    fp << prow << buf;
    printf("Wrote %s_data.csv and %s_params.csv\n", opts.export_ekf.c_str(),
           opts.export_ekf.c_str());
    return;
  }

  // --- Smoother ---
  gtsam::ISAM2Params isam_params;
  // GTSAM 4.3.0 default CHOLESKY throws Indeterminate on the combined IMU+bias
  // system; QR is numerically robust (see SimulationFixedLagSmoother).
  isam_params.factorization = gtsam::ISAM2Params::QR;
  isam_params.relinearizeSkip = 1;
  isam_params.relinearizeThreshold = 0.001;
  isam_params.findUnusedFactorSlots = true;
  gtsam::IncrementalFixedLagSmoother smoother(opts.lag, isam_params);

  gtsam::NonlinearFactorGraph graph;
  gtsam::Values values;
  gtsam::FixedLagSmoother::KeyTimestampMap timestamps;

  if constexpr (UseSE23) {
    auto epose_noise = gtsam::noiseModel::Diagonal::Sigmas(
        (gtsam::Vector(9) << A_att_rp, A_att_p, A_yaw, A_vel, A_vel, A_vel,
         A_pos, A_pos, A_pos_z)
            .finished());
    gtsam::Se23 ext0(R0, v0, p0);
    graph.addPrior<gtsam::Se23>(X(0), ext0, epose_noise);
    graph.addPrior<BIAS>(B(0), prior_bias, bias_noise);
    values.insert(X(0), ext0);
    values.insert(B(0), prior_bias);
    timestamps[X(0)] = t0_key;
    timestamps[B(0)] = t0_key;
  } else {
    auto pose_noise = gtsam::noiseModel::Diagonal::Sigmas(
        (gtsam::Vector(6) << A_att_rp, A_att_p, A_yaw, A_pos, A_pos, A_pos_z)
            .finished());
    auto vel_noise = gtsam::noiseModel::Isotropic::Sigma(3, A_vel);
    graph.addPrior<gtsam::Pose3>(X(0), pose0, pose_noise);
    graph.addPrior<gtsam::Vector3>(V(0), v0, vel_noise);
    graph.addPrior<BIAS>(B(0), prior_bias, bias_noise);
    values.insert(X(0), pose0);
    values.insert(V(0), v0);
    values.insert(B(0), prior_bias);
    timestamps[X(0)] = t0_key;
    timestamps[V(0)] = t0_key;
    timestamps[B(0)] = t0_key;
  }
  smoother.update(graph, values, timestamps);

  // --- RTK truth samples (for the position error) ---
  std::vector<double> rtk_t;
  std::vector<Eigen::Vector3d> rtk_p;
  for (size_t i = 0; i < d.t.size(); ++i)
    if (d.rtk_idx[i]) {
      rtk_t.push_back(d.t[i]);
      rtk_p.push_back(d.z_rtk[i]);
    }

  // --- Loop ---
  std::shared_ptr<PIM> preintegrated;
  if constexpr (UseSE23) {
    preintegrated = std::make_shared<PIM>(
        p, prior_bias, Eigen::Matrix<double, 15, 15>::Zero(), opts.increment,
        opts.cov_method);
  } else if constexpr (Stock) {
    preintegrated = std::make_shared<PIM>(p, prior_bias);
  } else {
    preintegrated = std::make_shared<PIM>(
        p, prior_bias, Eigen::Matrix<double, 15, 15>::Zero(),
        opts.legacy_use_gtsam_increment);
  }
  if constexpr (!Stock) preintegrated->setGMInWindowDecay(opts.gm_decay);
  StateType prev_state = [&] {
    if constexpr (UseSE23) return gtsam::Se23(R0, v0, p0);
    else return gtsam::NavState(pose0, v0);
  }();
  BIAS prev_bias = prior_bias;

  std::vector<gtsam::Rot3> est_R{R0};
  std::vector<Eigen::Vector3d> est_p{p0}, est_v{v0};
  std::vector<Eigen::Vector3d> pos_sigma{Eigen::Vector3d::Zero()};
  std::vector<Eigen::Vector3d> vel_sigma{Eigen::Vector3d::Zero()};
  std::vector<Eigen::Vector3d> att_sigma{Eigen::Vector3d::Zero()};
  // --start-time: placeholders for the skipped samples, so that the arrays
  // stay aligned with d.t (the output rows before the start are not valid).
  for (size_t k = 0; k < i0; ++k) {
    est_R.push_back(R0);
    est_p.push_back(p0);
    est_v.push_back(v0);
    pos_sigma.push_back(Eigen::Vector3d::Zero());
    vel_sigma.push_back(Eigen::Vector3d::Zero());
    att_sigma.push_back(Eigen::Vector3d::Zero());
  }

  // Propagated variance anchors (grow sigma while coasting on IMU).
  // Marginal covariance blocks at the last keyframe (logging only): body
  // frame for the attitude, the position and the SE23 velocity; NED for the
  // legacy velocity (see CovarianceFrames.hpp).
  Eigen::Matrix3d last_pos_cov = Eigen::Matrix3d::Zero();
  Eigen::Matrix3d last_vel_cov = Eigen::Matrix3d::Zero();
  Eigen::Matrix3d last_att_cov = Eigen::Matrix3d::Zero();

  // preintMeasCov diagonal block layout: legacy [theta,pos,vel]; se23
  // [theta,nu(vel),rho(pos)].
  // Same approximation as before (keyframe marginal + preintegrated noise),
  // with full blocks: the preintegrated blocks are in the current body frame,
  // so the sums are rotated with the predicted attitude R to NED / Euler.
  auto propagated_sigmas = [&](Eigen::Vector3d& ps, Eigen::Vector3d& vs,
                               Eigen::Vector3d& as, const gtsam::Rot3& R) {
    const auto C = preintegrated->preintMeasCov();
    Eigen::Matrix3d att_c = C.template block<3, 3>(0, 0);
    Eigen::Matrix3d pos_c, vel_c;
    if constexpr (Stock) {
      // GTSAM TangentPreintegration: [theta, pos, vel] in the frame of
      // keyframe i, theta in tangent coordinates. Exp(theta + d) =
      // Exp(theta) Exp(J_r(theta) d), so J_r maps d to the body frame at j;
      // position and velocity rotate with the attitude at keyframe i.
      const Eigen::Matrix3d Jr =
          gtsam::Rot3::ExpmapDerivative(preintegrated->theta());
      att_c = Jr * att_c * Jr.transpose();
      pos_c = C.template block<3, 3>(3, 3);
      vel_c = C.template block<3, 3>(6, 6);
      const Eigen::Matrix3d Ri = prev_state.attitude().matrix();
      vs = (last_vel_cov + Ri * vel_c * Ri.transpose()).diagonal().cwiseSqrt();
      ps = parnav::sigmaNed(prev_state.attitude(), last_pos_cov + pos_c);
      as = parnav::sigmaEuler(R, last_att_cov + att_c);
      return;
    } else if constexpr (UseSE23) {
      vel_c = C.template block<3, 3>(3, 3);
      pos_c = C.template block<3, 3>(6, 6);
      vs = parnav::sigmaNed(R, last_vel_cov + vel_c);
    } else {
      pos_c = C.template block<3, 3>(3, 3);
      vel_c = C.template block<3, 3>(6, 6);
      const Eigen::Matrix3d Rm = R.matrix();
      vs = (last_vel_cov + Rm * vel_c * Rm.transpose()).diagonal().cwiseSqrt();
    }
    ps = parnav::sigmaNed(R, last_pos_cov + pos_c);
    as = parnav::sigmaEuler(R, last_att_cov + att_c);
  };

  double accumulated_time = 0.0;
  int correction_count = 0;
  const auto start = std::chrono::system_clock::now();
  const auto N = static_cast<int64_t>(d.t.size());
  bool aborted_early = false;

  for (int64_t idx = static_cast<int64_t>(i0) + 1; idx < N; ++idx) try {
      const double dt = d.t[idx] - d.t[idx - 1];
      accumulated_time += dt;
      const double t_now = d.t[idx];
      Eigen::Vector3d w_use = d.w_m[idx];
      if (opts.earth_rate) {
        // Body attitude now = state i composed with the preintegrated rotation.
        gtsam::Rot3 R_now;
        if constexpr (UseSE23)
          R_now = prev_state.rotation() * preintegrated->deltaXij().rotation();
        else
          R_now = prev_state.attitude() * preintegrated->deltaRij();
        w_use -= R_now.unrotate(w_ie_n);
      }
      const Eigen::Vector3d f_use =
          d.f_m[idx] + 0.5 * opts.nu_rot * dt * w_use.cross(d.f_m[idx]);
      preintegrated->integrateMeasurement(f_use, w_use, dt);

      // Which measurements fire this tick. For pars/uwb we bootstrap with
      // GNSS (RTK) until switch_time, then hand over to the target aiding.
      bool use_gnss = false, use_bt = false, use_uwb = false;
      const bool bootstrap = (opts.aiding != Aiding::Gnss) &&
                             (accumulated_time < opts.switch_time);
      if (bootstrap || opts.aiding == Aiding::Gnss) {
        use_gnss = d.rtk_idx[idx] != 0;
      } else if (opts.aiding == Aiding::Pars) {
        use_bt = (d.df_idx[idx] || d.cs_idx[idx]);
      } else {  // Aiding::Uwb
        for (int u = 0; u < Data::NUM_UWB; ++u)
          if (d.uwb_idx[u][idx]) { use_uwb = true; break; }
      }
      for (const auto& [t0, len] : opts.outages)
        if (t_now >= t0 && t_now < t0 + len) use_gnss = use_bt = use_uwb = false;

      const bool has_meas = use_gnss || use_bt || use_uwb;
      if (!has_meas) {
        // Coast: log the predicted state with propagated uncertainty.
        Eigen::Vector3d ps, vs, as;
        if constexpr (UseSE23) {
          gtsam::Se23 prop =
              preintegrated->predict(prev_state, prev_bias);
          est_R.push_back(prop.rotation());
          est_p.push_back(prop.x(1));
          est_v.push_back(prop.x(0));
        } else {
          gtsam::NavState prop = preintegrated->predict(prev_state, prev_bias);
          est_R.push_back(prop.pose().rotation());
          est_p.push_back(prop.pose().translation());
          est_v.push_back(prop.v());
        }
        propagated_sigmas(ps, vs, as, est_R.back());
        pos_sigma.push_back(ps);
        vel_sigma.push_back(vs);
        att_sigma.push_back(as);
        continue;
      }
      correction_count++;

      graph.resize(0);
      values.clear();
      timestamps.clear();

      // IMU factor
      if constexpr (UseSE23) {
        graph.add(FactorSE23(X(correction_count - 1), X(correction_count),
                             B(correction_count - 1), B(correction_count),
                             *preintegrated));
      } else {
        graph.add(FactorLegacy(X(correction_count - 1), V(correction_count - 1),
                              X(correction_count), V(correction_count),
                              B(correction_count - 1), B(correction_count),
                              *preintegrated));
      }

      // Predict + insert
      if constexpr (UseSE23) {
        gtsam::Se23 prop =
            preintegrated->predict(prev_state, prev_bias);
        values.insert(X(correction_count), prop);
        values.insert(B(correction_count), prev_bias);
        timestamps[X(correction_count)] = t_now;
        timestamps[B(correction_count)] = t_now;
      } else {
        gtsam::NavState prop = preintegrated->predict(prev_state, prev_bias);
        values.insert(X(correction_count), prop.pose());
        values.insert(V(correction_count), prop.v());
        values.insert(B(correction_count), prev_bias);
        timestamps[X(correction_count)] = t_now;
        timestamps[V(correction_count)] = t_now;
        timestamps[B(correction_count)] = t_now;
      }

      // Aiding factors
      if (use_gnss) {
        if constexpr (UseSE23)
          graph.add(GPSFactorSE23(X(correction_count), d.z_rtk[idx], gnss_noise));
        else
          graph.add(gtsam::GPSFactor(X(correction_count), d.z_rtk[idx],
                                     gnss_noise));
      }
      if (use_bt) {
        if (d.df_idx[idx]) {
          graph.add(parnav::AzimuthFactor<PoseParam>(
              X(correction_count), pars_azi_noise, d.df_azi[idx], t_rn, R_rn));
          graph.add(parnav::ElevationFactor<PoseParam>(
              X(correction_count), pars_ele_noise, d.df_ele[idx], t_rn, R_rn));
        }
        if (d.cs_idx[idx]) {
          graph.add(parnav::RangeFactor<PoseParam>(
              X(correction_count), pars_range_noise, d.cs_range[idx], t_rn,
              R_rn));
        }
      }
      if (use_uwb) {
        for (int u = 0; u < Data::NUM_UWB; ++u) {
          if (!d.uwb_idx[u][idx]) continue;
          graph.add(parnav::RangeFactor<PoseParam>(
              X(correction_count), uwb_noise, d.uwb_range[u][idx],
              uwb_anchors[u]));
        }
      }

      smoother.update(graph, values, timestamps);
      gtsam::Values result = smoother.calculateEstimate();

      gtsam::Rot3 R_est;
      gtsam::Point3 p_est;
      gtsam::Vector3 v_est;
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
      prev_bias = result.at<BIAS>(B(correction_count));
      preintegrated->resetIntegrationAndSetBias(prev_bias);
      if (bias_log) bias_log->emplace_back(t_now, prev_bias.vector());
      est_R.push_back(R_est);
      est_p.push_back(p_est);
      est_v.push_back(v_est);

      Eigen::Vector3d sp = Eigen::Vector3d::Zero();
      Eigen::Vector3d sv = Eigen::Vector3d::Zero();
      Eigen::Vector3d sa = Eigen::Vector3d::Zero();
      try {
        // Marginals in the body frame -> NED / Euler (CovarianceFrames.hpp).
        gtsam::Matrix Cx = smoother.marginalCovariance(X(correction_count));
        if constexpr (UseSE23) {
          // ExtendedPose3 9x9: [theta(0-2), nu/vel(3-5), rho/pos(6-8)]
          last_att_cov = Cx.block<3, 3>(0, 0);
          last_vel_cov = Cx.block<3, 3>(3, 3);
          last_pos_cov = Cx.block<3, 3>(6, 6);
          sv = parnav::sigmaNed(R_est, last_vel_cov);
        } else {
          gtsam::Matrix Cv = smoother.marginalCovariance(V(correction_count));
          last_att_cov = Cx.block<3, 3>(0, 0);
          last_pos_cov = Cx.block<3, 3>(3, 3);
          last_vel_cov = Cv.block<3, 3>(0, 0);  // NED already
          sv = last_vel_cov.diagonal().cwiseSqrt();
        }
        sa = parnav::sigmaEuler(R_est, last_att_cov);
        sp = parnav::sigmaNed(R_est, last_pos_cov);
      } catch (const std::exception&) {
      }
      pos_sigma.push_back(sp);
      vel_sigma.push_back(sv);
      att_sigma.push_back(sa);

      if (correction_count % 100 == 0)
        printf("step %lld t=%.2f p=[%.2f %.2f %.2f]\n",
               static_cast<long long>(idx), t_now, p_est.x(), p_est.y(),
               p_est.z());
    } catch (const gtsam::IndeterminateSystemException& e) {
      fprintf(stderr, "Indeterminate at idx=%lld t=%.2f: %s (coasting)\n",
              static_cast<long long>(idx), d.t[idx], e.what());
      preintegrated->resetIntegrationAndSetBias(prev_bias);
      Eigen::Vector3d ps, vs, as;
      if constexpr (UseSE23) {
        gtsam::Se23 prop =
            preintegrated->predict(prev_state, prev_bias);
        est_R.push_back(prop.rotation());
        est_p.push_back(prop.x(1));
        est_v.push_back(prop.x(0));
      } else {
        gtsam::NavState prop = preintegrated->predict(prev_state, prev_bias);
        est_R.push_back(prop.pose().rotation());
        est_p.push_back(prop.pose().translation());
        est_v.push_back(prop.v());
      }
      propagated_sigmas(ps, vs, as, est_R.back());
      pos_sigma.push_back(ps);
      vel_sigma.push_back(vs);
      att_sigma.push_back(as);
      continue;
    } catch (const std::exception& e) {
      fprintf(stderr, "Exception at idx=%lld t=%.2f: %s\n",
              static_cast<long long>(idx), d.t[idx], e.what());
      aborted_early = true;
      break;
    }

  if (aborted_early)
    while (static_cast<int64_t>(est_p.size()) < N) {
      est_R.push_back(est_R.back());
      est_p.push_back(est_p.back());
      est_v.push_back(est_v.back());
      pos_sigma.push_back(pos_sigma.back());
      vel_sigma.push_back(vel_sigma.back());
      att_sigma.push_back(att_sigma.back());
    }

  auto end = std::chrono::system_clock::now();
  std::chrono::duration<double> elapsed = end - start;
  printf("Final position: [%.4f, %.4f, %.4f]\n", est_p.back().x(),
         est_p.back().y(), est_p.back().z());
  printf("Elapsed: %.3f s | horizon: %.1f s | corrections: %d\n",
         elapsed.count(), accumulated_time, correction_count);
  if (bias_log) return;  // pass 1 of the in-flight calibration: no output

  // --- Write result CSV in the plot_3sigma.py column layout ---
  const std::string bias_tag =
      std::is_same_v<BIAS, gtsam::imuBias::GaussMarkovBias> ? "gm" : "cb";
  const std::string se23_tag = UseSE23 ? "_se23" : Stock ? "_gtsam" : "";
  const std::string out_file =
      opts.output_dir + "bledar_" + bias_tag + se23_tag + ".csv";
  std::ofstream out(out_file);
  if (!out) {
    std::cerr << "Could not open output " << out_file << "\n";
    return;
  }
  out << "t,pos_n,pos_e,pos_d,vel_n,vel_e,vel_d,roll,pitch,yaw,"
      << "pos_err_n,pos_err_e,pos_err_d,vel_err_n,vel_err_e,vel_err_d,"
      << "att_err_roll,att_err_pitch,att_err_yaw,"
      << "acc_bias_err_x,acc_bias_err_y,acc_bias_err_z,"
      << "gyro_bias_err_x,gyro_bias_err_y,gyro_bias_err_z,"
      << "sig3_roll,sig3_pitch,sig3_yaw,"
      << "sig3_pos_n,sig3_pos_e,sig3_pos_d,"
      << "sig3_vel_n,sig3_vel_e,sig3_vel_d,"
      << "sig3_ab_x,sig3_ab_y,sig3_ab_z,"
      << "sig3_gb_x,sig3_gb_y,sig3_gb_z\n";

  const size_t n_rows = std::min(est_p.size(), static_cast<size_t>(N));
  for (size_t i = 0; i < n_rows; i += opts.output_stride) {
    const auto& ep = est_p[i];
    const auto& ev = est_v[i];
    const auto rpy = Eigen::Vector3d(est_R[i].roll(), est_R[i].pitch(),
                                     est_R[i].yaw());
    // Position error vs the RTK truth interpolated to this timestamp.
    const Eigen::Vector3d rtk = interp_rtk(rtk_t, rtk_p, d.t[i]);
    const Eigen::Vector3d pe = ep - rtk;
    const auto& s3p = pos_sigma[i];
    const auto& s3v = vel_sigma[i];
    const auto& s3a = att_sigma[i];
    char buf[1024];
    snprintf(buf, sizeof(buf),
             "%.6f,"
             "%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,"
             "%.6f,%.6f,%.6f,0,0,0,"    // pos_err, vel_err(0)
             "0,0,0,"                    // att_err(0)
             "0,0,0,0,0,0,"              // bias_err(0)
             "%.8f,%.8f,%.8f,"           // sig3 att
             "%.8f,%.8f,%.8f,"           // sig3 pos
             "%.8f,%.8f,%.8f,"           // sig3 vel
             "0,0,0,0,0,0\n",            // sig3 bias(0)
             d.t[i], ep.x(), ep.y(), ep.z(), ev.x(), ev.y(), ev.z(), rpy.x(),
             rpy.y(), rpy.z(), pe.x(), pe.y(), pe.z(), 3.0 * s3a.x(),
             3.0 * s3a.y(), 3.0 * s3a.z(), 3.0 * s3p.x(), 3.0 * s3p.y(),
             3.0 * s3p.z(), 3.0 * s3v.x(), 3.0 * s3v.y(), 3.0 * s3v.z());
    out << buf;
  }
  printf("Saved results to %s\n", out_file.c_str());
}

// ============================================================================
// Main
// ============================================================================

// In-flight calibration (option A1, two passes). Pass 1 runs the CB model with
// the same preintegration and logs the bias estimate after each update. The
// mean over [t_motor + w0, t_motor + w1] is the in-flight offset. The function
// subtracts it from all IMU samples after motor start, on top of the static
// calibration. A GM bias then reverts to the in-flight value, not to the
// motors-off value. This is an offline step: it uses aided data of the same
// flight.
static bool inflight_calibrate(Data& d, const Options& opts) {
  using CB = gtsam::imuBias::ConstantBias;
  std::vector<std::pair<double, gtsam::Vector6>> log;
  printf("In-flight calibration: pass 1 (CB)\n");
  if (opts.use_se23) run_estimation<CB, true>(d, opts, &log);
  else run_estimation<CB, false>(d, opts, &log);
  const double a = d.t_motor + opts.inflight_w0, b = d.t_motor + opts.inflight_w1;
  gtsam::Vector6 sum = gtsam::Vector6::Zero();
  size_t n = 0;
  for (const auto& [tt, bv] : log)
    if (tt >= a && tt <= b) {
      sum += bv;
      ++n;
    }
  if (n == 0) {
    std::cerr << "inflight_calibrate: no bias estimate in [" << a << ", " << b
              << "] s\n";
    return false;
  }
  const gtsam::Vector6 db = sum / static_cast<double>(n);
  const double r2dh_ = 180.0 / M_PI * 3600.0, mg_ = 9.80665e-3;
  printf("INFLIGHT_OFFSET %.9g,%.9g,%.9g,%.9g,%.9g,%.9g\n", db(0) / mg_,
         db(1) / mg_, db(2) / mg_, db(3) * r2dh_, db(4) * r2dh_, db(5) * r2dh_);
  for (size_t i = 0; i < d.t.size(); ++i)
    if (d.t[i] >= d.t_motor) {
      d.f_m[i] -= db.head<3>();
      d.w_m[i] -= db.tail<3>();
    }
  const double r2dh = 180.0 / M_PI * 3600.0, mg = 9.80665e-3;
  printf("In-flight calibration: window %.1f..%.1f s (%zu updates), applied "
         "from motor start %.1f s\n", a, b, n, d.t_motor);
  printf("  accel offset [mg]    = [%.3f %.3f %.3f]\n", db(0) / mg, db(1) / mg,
         db(2) / mg);
  printf("  gyro  offset [deg/h] = [%.2f %.2f %.2f]\n", db(3) * r2dh,
         db(4) * r2dh, db(5) * r2dh);
  printf("  pass 1 accel bias [mg] at:");
  for (size_t k = 0; k < log.size(); k += 200)
    printf(" %.0fs(%.1f,%.1f,%.1f)", log[k].first, log[k].second(0) / mg,
           log[k].second(1) / mg, log[k].second(2) / mg);
  printf("\n");
  return true;
}

int main(int argc, char** argv) {
  Options opts;
  if (!parse_args(argc, argv, opts)) return 1;
  if (opts.inflight_calib && !opts.static_calib) {
    printf("In-flight calibration needs the static calibration: "
           "--static-calib set to on\n");
    opts.static_calib = true;
  }

  if (opts.use_music) opts.base_path += "_root";

  const char* aiding_name = opts.aiding == Aiding::Gnss   ? "GNSS (RTK)"
                            : opts.aiding == Aiding::Pars ? "PARS (DF+CS)"
                                                          : "UWB";
  printf("Base:    %s\n", opts.base_path.c_str());
  printf("Mode:    %s | %s | aiding=%s\n",
         opts.use_se23 ? "SE_2(3)" : "SE(3)", opts.use_gm ? "GM bias" : "CB bias",
         aiding_name);
  for (const auto& [t0, len] : opts.outages)
    printf("Outage:  no aiding in [%.1f, %.1f) s\n", t0, t0 + len);

  auto data = load_data(opts.base_path);
  if (!data) return 1;
  opts.gravity =
      normal_gravity_wgs84(opts.latitude_deg * M_PI / 180.0,
                           opts.ellipsoid_height);
  printf("Loaded %zu samples | gravity %.6f m/s^2 (lat %.5f deg, h_ell %.2f m)\n",
         data->t.size(), opts.gravity, opts.latitude_deg,
         opts.ellipsoid_height);
  if (opts.static_calib &&
      !static_calibrate(*data, opts.gravity, opts.calib_t0, opts.calib_t1,
                        earth_rate_ned(opts.latitude_deg), opts.earth_rate,
                        opts.baseline_body_yaw_deg * M_PI / 180.0))
    return 1;
  if (opts.inflight_calib && opts.has_inflight_offset) {
    // Fixed offset (--inflight-offset), applied as pass 1 would apply it.
    const double* x = opts.inflight_offset;
    const double mg = 9.80665e-3, dh = M_PI / 180.0 / 3600.0;
    const Eigen::Vector3d da(x[0] * mg, x[1] * mg, x[2] * mg);
    const Eigen::Vector3d dg(x[3] * dh, x[4] * dh, x[5] * dh);
    for (size_t i = 0; i < data->t.size(); ++i)
      if (data->t[i] >= data->t_motor) {
        data->f_m[i] -= da;
        data->w_m[i] -= dg;
      }
    printf("In-flight calibration: fixed offset from motor start %.1f s\n",
           data->t_motor);
  } else if (opts.inflight_calib) {
    try {
      if (!inflight_calibrate(*data, opts)) return 1;
    } catch (const std::exception& e) {
      std::cerr << "Exception in pass 1: " << e.what() << "\n";
      return 2;
    }
  }
  if (opts.imu_decimate > 1) {
    if (opts.aiding == Aiding::Uwb) {
      std::cerr << "--imu-decimate supports only --aiding gnss or pars\n";
      return 1;
    }
    decimate_imu(*data, opts.imu_decimate);
  }
  if (opts.use_stock && opts.use_gm) {
    std::cerr << "--preint gtsam supports only --bias cb\n";
    return 1;
  }

  try {
    using CB = gtsam::imuBias::ConstantBias;
    using GM = gtsam::imuBias::GaussMarkovBias;
    if (opts.use_stock)
      run_estimation<CB, false, true>(*data, opts);
    else if (opts.use_se23 && opts.use_gm)
      run_estimation<GM, true>(*data, opts);
    else if (opts.use_se23)
      run_estimation<CB, true>(*data, opts);
    else if (opts.use_gm)
      run_estimation<GM, false>(*data, opts);
    else
      run_estimation<CB, false>(*data, opts);
  } catch (const std::exception& e) {
    std::cerr << "Exception: " << e.what() << "\n";
    return 2;
  }
  return 0;
}
