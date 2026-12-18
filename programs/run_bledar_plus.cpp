/**
 * @file run_bledar_plus.cpp
 * @brief Multirotor fixed-lag smoother for the 2026-11-03 data set (T9),
 *        with stock GTSAM: Pose3/Vector3 states, ConstantBias,
 *        PreintegratedCombinedMeasurements and CombinedImuFactor.
 *
 * Phases:
 *   [start, handover)  GNSS position (GPSFactorArm, moving-base antenna lever
 *                      arm) and dual-antenna heading.
 *   [handover, end]    one aiding mode, no GNSS:
 *                        dfcs : DF azimuth/elevation + CS range to R5 (the
 *                               ground station)
 *                        cs   : CS ranges to the five reflectors R1..R5
 *                        uwb  : UWB ranges to the five anchors
 *                        cs + --estimate-beacons: CS multilateration with
 *                               the reflector positions as states (online
 *                               calibration); see below
 *                        dfbaro: DF azimuth/elevation + barometer height
 *                               (BaroFactorKnownPoint; pressure bias from
 *                               the GNSS height in the last 30 s before
 *                               the handover)
 *                        gnss : GNSS and heading with a repeated outage
 *                               (--gnss-cycle), NIS of the first GNSS fix
 *                               after each outage (IMU noise tuning)
 * The aiding factors have a Geman-McClure kernel, by default with the GTSAM
 * constant (c = 1, --gm-c; c <= 0: no kernel).
 *
 * --estimate-beacons (mode cs): the five reflector positions are states
 * L(l), l = 1..5, estimated online from the start of the run. Initial guess
 * (--beacon-init): zero = all at the ground station (t_rn); random = uniform
 * in a disc of radius --beacon-radius around the ground station, at its
 * height (--beacon-seed). Each L(l) has a weak isotropic prior at its
 * initial guess (--beacon-prior-sigma), because one range cannot fix a 3D
 * point. All CS ranges are pose-reflector range factors; GNSS and heading
 * aid the poses until the handover. The L(l) timestamps are renewed at each
 * keyframe, so the fixed-lag smoother never marginalises them. Output:
 * beacons_cs.csv (estimate and 1-sigma every second) and
 * beacons_init_cs.csv (initial guess).
 *
 * NIS: for each aiding measurement after the handover, the program first
 * adds the IMU factor, then takes the predicted pose and its marginal
 * covariance P, and only then adds the measurement factors:
 *   NIS = e^2 / (H P H^T + sigma^2)   (e and H without the robust kernel).
 *
 * Input: the CSV files of export_t9_estimation.m in --data-dir.
 * Output in --output-dir: est_<mode>.csv (state, 1-sigma, bias at each
 * keyframe) and nis_<mode>.csv.
 */

#include <gtsam/geometry/Pose3.h>
#include <gtsam/geometry/Rot3.h>
#include <gtsam/inference/Symbol.h>
#include <gtsam/linear/NoiseModel.h>
#include <gtsam/navigation/CombinedImuFactor.h>
#include <gtsam/navigation/GPSFactor.h>
#include <gtsam/navigation/ImuBias.h>
#include <gtsam/navigation/NavState.h>
#include <gtsam/nonlinear/ISAM2.h>
#include <gtsam/nonlinear/IncrementalFixedLagSmoother.h>
#include <gtsam/nonlinear/NonlinearFactorGraph.h>
#include <gtsam/nonlinear/Values.h>
#include <gtsam/sam/RangeFactor.h>

#include <Eigen/Core>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include "AzimuthFactor.hpp"
#include "BaroFactorKnownPoint.hpp"
#include "CovarianceFrames.hpp"
#include "ElevationFactor.hpp"
#include "RangeFactor.hpp"

using gtsam::symbol_shorthand::B;
using gtsam::symbol_shorthand::L;
using gtsam::symbol_shorthand::V;
using gtsam::symbol_shorthand::X;

static inline double deg2rad(double d) { return d * M_PI / 180.0; }
static inline double wrap_pi(double a) { return std::atan2(std::sin(a), std::cos(a)); }

// ============================================================================
// Options
// ============================================================================

enum class Mode { DfCs, Cs, Uwb, Gnss, DfBaro };

struct Options {
  std::string data_dir, output_dir;
  Mode mode = Mode::DfCs;
  double start = -1.0, handover = -1.0, end = 1e12;  // [s] TOV; < 0: required
  double lag = 5.0;                                   // smoother lag [s]
  double key_dt = 0.1;  // IMU-only keyframe when no measurement for this [s]
  // Datasheet white-noise inflation (in-flight vibration). Tuned with
  // --mode gnss (10 s outages, flights 2 and 4): at 3/30 the mean NIS of the
  // first GNSS fix after an outage is 3.4 and 4.2 (chi2(3): 3). The run_bledar
  // values 33/100 give 0.67 and 0.65.
  double acc_noise_scaling = 3.0, gyro_noise_scaling = 30.0;
  // Measurement sigmas.
  double gnss_sigma_h = 0.5, gnss_sigma_v = 1.0;  // [m]
  // --mode gnss (IMU noise tuning): after the handover, GNSS for gnss_on s,
  // then no aiding for gnss_off s, repeated.
  double gnss_on = 20.0, gnss_off = 10.0;
  double head_sigma_deg = 1.0;
  double df_az_sigma_deg = 5.0, df_el_sigma_deg = 5.0;  // as run_bledar
  double cs_sigma = 3.5, uwb_sigma = 1.5;
  // Barometer height [m]. Flight 2: robust std of the baro height against
  // RTK 0.6 m, offset drift about 2 m over the flight.
  double baro_sigma = 1.0;
  double gm_c = 1.0;  // Geman-McClure constant (GTSAM default 1)
  // --cs-raw: CS ranges from cs_raw.csv (in [0, P), no ambiguity resolution).
  // --cs-gate g > 0: each CS range takes the alias r + kP nearest to the
  // predicted range and is used only if its NIS against the prediction is
  // at most g (chi2(1): 6.63 = 99 %). Rejected ranges are logged as
  // cs_rejected in the NIS file.
  // --cs-gate-chance c: also reject when a random value in [0, P) would
  // pass the gate with probability 2 sqrt(g S) / P > c (prediction too
  // uncertain to choose the alias). 0 = off.
  // --cs-resolved (with --cs-raw): a raw range that the ambiguity resolver
  // accepted (cs.csv) keeps the resolver alias; it is gated, but without
  // the chance limit.
  bool cs_raw = false, cs_resolved = false;
  // --level-at-start: initial roll and pitch from the mean specific force
  // over [start, start + 3 s] instead of the static window (flight 2
  // sub-flights: the drone stands at another tilt after each landing).
  bool level_at_start = false;
  // --v0-gnss: initial velocity from the GNSS displacement over
  // [start - 1, start + 1] (sigma 0.3 m/s) instead of zero (sigma 0.1 m/s).
  // Flight 2 sub-flights: the drone moves before the take-off.
  bool v0_gnss = false;
  // --cs-max-radial-speed v: after the handover, reject a CS range when the
  // estimated radial speed to its reflector is v m/s or more (0: off). Above
  // about 2.5 m/s the CS tone phase is random (usable_t9 report, Table 7).
  double cs_max_vr = 0.0;
  // --cs-min-coherence c: drop a CS range whose phase coherence (column 3 of
  // cs_coherence.csv, export_t9_estimation.m) is below c (0: off). Flight 2:
  // C > 0.5 keeps 97 % of the correct procedures (cs_coherence_t9.m).
  double cs_min_coh = 0.0;
  // --cs-file f: CS ranges from f in the data directory instead of cs.csv
  // (flight 3: cs_synth.csv, synthetic R5 ranges of make_f3_synthetic_cs.m).
  std::string cs_file;
  // --no-heading: no dual-antenna heading factor (the initial yaw still
  // comes from the heading). Test of the heading reference.
  bool no_heading = false;
  // --heading-offset [deg]: subtracted from the measured dual-antenna
  // heading (also for the initial yaw). The heading of the baseline differs
  // from the IMU frame: with GNSS position only (--no-heading), the yaw
  // settles 3.2 deg (flight 4) and 3.4 deg (flight 2) below the RTK heading.
  double heading_offset_deg = 0.0;
  // --estimate-beacons: CS reflector positions as states (mode cs).
  bool estimate_beacons = false;
  bool beacon_random = false;  // --beacon-init {zero|random}
  double beacon_radius = 50.0, beacon_prior_sigma = 50.0;  // [m]
  unsigned beacon_seed = 1;
  // --dfcs-link l: dfcs mode uses the CS range to reflector Rl (default 5,
  // R5 at the ground station). The DF stays at the ground station.
  int dfcs_link = 5;
  // --range-tiers r1,r2,k1,k2,k3: DF azimuth/elevation and CS sigmas are
  // multiplied by k1 (range < r1), k2 (r1..r2) or k3 (>= r2). Range: from
  // the last estimate to the ground station (DF, CS R5 in dfcs) or to the
  // reflector (gated CS: from the prediction). Default: off (all 1).
  double tier_r1 = 1e300, tier_r2 = 1e300, tier_k[3] = {1.0, 1.0, 1.0};
  double cs_gate = 0.0, cs_gate_chance = 0.0;
  // Constant range offsets [m], subtracted from the measured ranges: CS by
  // reflector R1..R5, UWB by anchor 1..5 (calibration against RTK).
  double cs_offset[5] = {0, 0, 0, 0, 0}, uwb_offset[5] = {0, 0, 0, 0, 0};
  // Site for the WGS84 normal gravity: UWB anchor 1 (ground station).
  double latitude_deg = 63.3970192, ellipsoid_height = 139.928;
};

static void print_usage(const char* prog) {
  std::cerr
      << "Usage: " << prog << " --data-dir <dir> --output-dir <dir>\n"
      << "         --mode {dfcs|cs|uwb|gnss|dfbaro} --start <s> --handover <s> [--end <s>]\n"
      << "  --gnss-sigma <h,v>        GNSS sigma [m] (default 0.5,1.0)\n"
      << "  --gnss-cycle <on,off>     gnss mode: GNSS on/off after the handover\n"
      << "                            [s] (default 20,10)\n"
      << "  --lag <s>                 smoother lag (default 5)\n"
      << "  --key-dt <s>              IMU-only keyframe interval (default 0.1)\n"
      << "  --acc-noise-scaling <s>   (default 3)\n"
      << "  --gyro-noise-scaling <s>  (default 30)\n"
      << "  --df-az-sigma <deg>       DF azimuth sigma (default 5)\n"
      << "  --df-el-sigma <deg>       DF elevation sigma (default 5)\n"
      << "  --cs-sigma <m>            CS range sigma (default 3.5)\n"
      << "  --uwb-sigma <m>           UWB range sigma (default 1.5)\n"
      << "  --baro-sigma <m>          barometer height sigma (default 1)\n"
      << "  --no-heading              no dual-antenna heading factor\n"
      << "  --estimate-beacons        cs mode: reflector positions as states\n"
      << "  --beacon-init <zero|random>  initial guess (default zero = at GS)\n"
      << "  --beacon-radius <m>       random: disc radius (default 50)\n"
      << "  --beacon-seed <n>         random: seed (default 1)\n"
      << "  --beacon-prior-sigma <m>  prior at the initial guess (default 50)\n"
      << "  --dfcs-link <l>           dfcs mode: CS reflector Rl (default 5)\n"
      << "  --heading-offset <deg>    subtracted from the heading (default 0)\n"
      << "  --range-tiers <r1,r2,k1,k2,k3>  DF/CS sigma x k by range tier\n"
      << "  --gm-c <c>                Geman-McClure constant (default 1)\n"
      << "  --cs-raw                  CS from cs_raw.csv (no ambiguity resolution)\n"
      << "  --level-at-start          roll/pitch from [start, start+3 s], not the static window\n"
      << "  --v0-gnss                 initial velocity from GNSS, not zero\n"
      << "  --cs-max-radial-speed <v> reject CS at radial speed >= v m/s (0: off)\n"
      << "  --cs-min-coherence <c>    drop CS with phase coherence below c (0: off)\n"
      << "  --cs-file <f>             CS from <data-dir>/<f> instead of cs.csv\n"
      << "  --cs-resolved             with --cs-raw: keep the resolver alias where\n"
      << "                            cs.csv has the range\n"
      << "  --cs-gate <g>             nearest alias + NIS gate for CS (0 = off)\n"
      << "  --cs-gate-chance <c>      reject when 2 sqrt(g S)/P > c (0 = off)\n"
      << "  --cs-offsets o1,..,o5     CS range offsets R1..R5 [m] (default 0)\n"
      << "  --uwb-offsets o1,..,o5    UWB range offsets, anchors 1..5 [m]\n";
}

static bool parse_args(int argc, char** argv, Options& o) {
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto val = [&]() -> std::string {
      if (i + 1 >= argc) {
        std::cerr << a << " requires a value\n";
        std::exit(1);
      }
      return argv[++i];
    };
    if (a == "-h" || a == "--help") { print_usage(argv[0]); std::exit(0); }
    else if (a == "--data-dir") o.data_dir = val();
    else if (a == "--output-dir") o.output_dir = val();
    else if (a == "--mode") {
      const std::string m = val();
      if (m == "dfcs") o.mode = Mode::DfCs;
      else if (m == "cs") o.mode = Mode::Cs;
      else if (m == "uwb") o.mode = Mode::Uwb;
      else if (m == "gnss") o.mode = Mode::Gnss;
      else if (m == "dfbaro") o.mode = Mode::DfBaro;
      else { std::cerr << "Unknown --mode " << m << "\n"; return false; }
    }
    else if (a == "--start") o.start = std::stod(val());
    else if (a == "--handover") o.handover = std::stod(val());
    else if (a == "--end") o.end = std::stod(val());
    else if (a == "--lag") o.lag = std::stod(val());
    else if (a == "--key-dt") o.key_dt = std::stod(val());
    else if (a == "--acc-noise-scaling") o.acc_noise_scaling = std::stod(val());
    else if (a == "--gyro-noise-scaling") o.gyro_noise_scaling = std::stod(val());
    else if (a == "--df-az-sigma") o.df_az_sigma_deg = std::stod(val());
    else if (a == "--df-el-sigma") o.df_el_sigma_deg = std::stod(val());
    else if (a == "--cs-sigma") o.cs_sigma = std::stod(val());
    else if (a == "--uwb-sigma") o.uwb_sigma = std::stod(val());
    else if (a == "--baro-sigma") o.baro_sigma = std::stod(val());
    else if (a == "--gm-c") o.gm_c = std::stod(val());
    else if (a == "--cs-raw") o.cs_raw = true;
    else if (a == "--level-at-start") o.level_at_start = true;
    else if (a == "--v0-gnss") o.v0_gnss = true;
    else if (a == "--cs-max-radial-speed") o.cs_max_vr = std::stod(val());
    else if (a == "--cs-min-coherence") o.cs_min_coh = std::stod(val());
    else if (a == "--cs-file") o.cs_file = val();
    else if (a == "--no-heading") o.no_heading = true;
    else if (a == "--estimate-beacons") o.estimate_beacons = true;
    else if (a == "--beacon-init") {
      const std::string v = val();
      if (v != "zero" && v != "random") return false;
      o.beacon_random = v == "random";
    }
    else if (a == "--beacon-radius") o.beacon_radius = std::stod(val());
    else if (a == "--beacon-seed") o.beacon_seed = std::stoul(val());
    else if (a == "--beacon-prior-sigma") o.beacon_prior_sigma = std::stod(val());
    else if (a == "--dfcs-link") o.dfcs_link = std::stoi(val());
    else if (a == "--heading-offset") o.heading_offset_deg = std::stod(val());
    else if (a == "--range-tiers") {
      std::stringstream ss(val());
      std::string tok;
      double v[5] = {1e300, 1e300, 1, 1, 1};
      for (int j = 0; j < 5 && std::getline(ss, tok, ','); ++j) v[j] = std::stod(tok);
      o.tier_r1 = v[0]; o.tier_r2 = v[1];
      o.tier_k[0] = v[2]; o.tier_k[1] = v[3]; o.tier_k[2] = v[4];
    }
    else if (a == "--cs-resolved") o.cs_resolved = true;
    else if (a == "--cs-gate") o.cs_gate = std::stod(val());
    else if (a == "--cs-gate-chance") o.cs_gate_chance = std::stod(val());
    else if (a == "--cs-offsets" || a == "--uwb-offsets") {
      double* dst = (a == "--cs-offsets") ? o.cs_offset : o.uwb_offset;
      std::stringstream ss(val());
      std::string tok;
      for (int j = 0; j < 5 && std::getline(ss, tok, ','); ++j) dst[j] = std::stod(tok);
    }
    else if (a == "--gnss-sigma") {
      const std::string v = val();
      o.gnss_sigma_h = std::stod(v.substr(0, v.find(',')));
      o.gnss_sigma_v = std::stod(v.substr(v.find(',') + 1));
    } else if (a == "--gnss-cycle") {
      const std::string v = val();
      o.gnss_on = std::stod(v.substr(0, v.find(',')));
      o.gnss_off = std::stod(v.substr(v.find(',') + 1));
    }
    else { std::cerr << "Unknown option " << a << "\n"; return false; }
  }
  if (o.data_dir.empty() || o.output_dir.empty() || o.start < 0 ||
      o.handover < o.start) {
    print_usage(argv[0]);
    return false;
  }
  if (o.output_dir.back() != '/') o.output_dir += '/';
  return true;
}

// WGS84 normal gravity (Somigliana + second-order height term), as run_bledar.
static double normal_gravity_wgs84(double lat, double h) {
  const double a = 6378137.0, f = 1.0 / 298.257223563;
  const double ge = 9.7803253359, k = 0.00193185265241;
  const double e2 = 0.00669437999013, m = 0.00344978650684;
  const double s2 = std::sin(lat) * std::sin(lat);
  const double g0 = ge * (1.0 + k * s2) / std::sqrt(1.0 - e2 * s2);
  return g0 * (1.0 - 2.0 / a * (1.0 + f + m - 2.0 * f * s2) * h +
               3.0 * h * h / (a * a));
}

// ============================================================================
// Data
// ============================================================================

// CSV with a header line, all values numeric.
static std::vector<std::vector<double>> read_csv(const std::string& path) {
  std::vector<std::vector<double>> rows;
  std::ifstream f(path);
  if (!f) {
    std::cerr << "Could not open " << path << "\n";
    std::exit(1);
  }
  std::string line;
  std::getline(f, line);
  while (std::getline(f, line)) {
    if (line.empty()) continue;
    std::vector<double> r;
    const char* p = line.c_str();
    char* e = nullptr;
    while (*p) {
      r.push_back(std::strtod(p, &e));
      p = (*e == ',') ? e + 1 : e;
      if (e && *e == '\0') break;
    }
    rows.push_back(std::move(r));
  }
  return rows;
}

enum class Src { Gnss, Head, DfAz, DfEl, Cs, Uwb, Baro };

struct Event {
  double t;
  Src src;
  int ch;               // CS link (1..5) or UWB anchor (1..5); 0 otherwise
  Eigen::Vector3d z;    // GNSS: NED; else z(0) = value (CS: z(1) = 1 if
                        // the alias is known from the resolver; baro:
                        // pressure [kPa])
};

struct Data {
  std::vector<double> t;
  std::vector<Eigen::Vector3d> f, w;
  std::vector<Event> ev;  // sorted by time
  std::vector<gtsam::Point3> anchors;  // UWB anchor a at [a-1]
  gtsam::Point3 t_rn;                  // DF array / R5 position (NED)
  Eigen::Matrix3d R_rn;                // NED <- radio
};

static Data load_data(const std::string& dir, const double* cs_offset,
                      const double* uwb_offset, const char* cs_file,
                      bool with_resolved, double min_coh) {
  Data d;
  auto path = [&](const char* f) { return dir + "/" + f; };
  for (const auto& r : read_csv(path("imu.csv"))) {
    d.t.push_back(r[0]);
    d.f.emplace_back(r[1], r[2], r[3]);
    d.w.emplace_back(r[4], r[5], r[6]);
  }
  for (const auto& r : read_csv(path("gnss.csv")))
    if (r[4] == 2.0)  // carrier fixed only
      d.ev.push_back({r[0], Src::Gnss, 0, Eigen::Vector3d(r[1], r[2], r[3])});
  for (const auto& r : read_csv(path("head.csv")))
    d.ev.push_back({r[0], Src::Head, 0, Eigen::Vector3d(deg2rad(r[1]), 0, 0)});
  for (const auto& r : read_csv(path("df.csv"))) {
    d.ev.push_back({r[0], Src::DfAz, 0, Eigen::Vector3d(r[1], 0, 0)});
    d.ev.push_back({r[0], Src::DfEl, 0, Eigen::Vector3d(r[2], 0, 0)});
  }
  // Resolved ranges by (link, time in us), for --cs-resolved.
  std::map<std::pair<int, long long>, double> resolved;
  if (with_resolved)
    for (const auto& r : read_csv(path("cs.csv")))
      resolved[{static_cast<int>(r[1]), std::llround(r[0] * 1e6)}] = r[2];
  // Phase coherence by (link, time in us), for --cs-min-coherence.
  std::map<std::pair<int, long long>, double> coherence;
  if (min_coh > 0.0)
    for (const auto& r : read_csv(path("cs_coherence.csv")))
      coherence[{static_cast<int>(r[1]), std::llround(r[0] * 1e6)}] = r[2];
  size_t n_low_coh = 0;
  for (const auto& r : read_csv(path(cs_file))) {
    const int l = static_cast<int>(r[1]);
    if (min_coh > 0.0) {
      const auto c = coherence.find({l, std::llround(r[0] * 1e6)});
      if (c == coherence.end() || c->second < min_coh) {
        ++n_low_coh;
        continue;
      }
    }
    double z = r[2], known = 0.0;
    const auto it = resolved.find({l, std::llround(r[0] * 1e6)});
    if (it != resolved.end()) { z = it->second; known = 1.0; }
    d.ev.push_back({r[0], Src::Cs, l,
                    Eigen::Vector3d(z - cs_offset[l - 1], known, 0)});
  }
  for (const auto& r : read_csv(path("uwb.csv")))
    d.ev.push_back({r[0], Src::Uwb, static_cast<int>(r[1]),
                    Eigen::Vector3d(r[2] - uwb_offset[static_cast<int>(r[1]) - 1], 0, 0)});
  // Barometer (DUNE), optional: flights without baro.csv have no baro.
  if (std::ifstream(path("baro.csv")))
    for (const auto& r : read_csv(path("baro.csv")))
      d.ev.push_back({r[0], Src::Baro, 0, Eigen::Vector3d(r[1], 0, 0)});
  if (min_coh > 0.0)
    printf("CS coherence < %.2f (or none): %zu ranges dropped\n", min_coh, n_low_coh);
  std::stable_sort(d.ev.begin(), d.ev.end(),
                   [](const Event& a, const Event& b) { return a.t < b.t; });
  for (const auto& r : read_csv(path("anchors.csv")))
    d.anchors.emplace_back(r[1], r[2], r[3]);
  const auto radio = read_csv(path("radio.csv")).at(0);
  d.t_rn = gtsam::Point3(radio[0], radio[1], radio[2]);
  d.R_rn << radio[3], radio[4], radio[5], radio[6], radio[7], radio[8],
      radio[9], radio[10], radio[11];
  printf("Loaded %zu IMU samples (%.2f..%.2f s), %zu aiding events\n",
         d.t.size(), d.t.front(), d.t.back(), d.ev.size());
  return d;
}

// ============================================================================
// Dual-antenna heading factor: z = yaw of R_nb * b (b = baseline in body).
// ============================================================================

class HeadingFactor : public gtsam::NoiseModelFactorN<gtsam::Pose3> {
  Eigen::Vector3d b_;
  double z_;

 public:
  HeadingFactor(gtsam::Key k, double z, const Eigen::Vector3d& b,
                const gtsam::SharedNoiseModel& model)
      : gtsam::NoiseModelFactorN<gtsam::Pose3>(model, k), b_(b), z_(z) {}

  gtsam::Vector evaluateError(const gtsam::Pose3& x,
                              gtsam::OptionalMatrixType H) const override {
    const Eigen::Matrix3d R = x.rotation().matrix();
    const Eigen::Vector3d v = R * b_;
    if (H) {
      const double n2 = v.x() * v.x() + v.y() * v.y();
      const Eigen::RowVector3d dyaw_dv(-v.y() / n2, v.x() / n2, 0.0);
      H->setZero(1, 6);
      H->block<1, 3>(0, 0) = dyaw_dv * (-R * gtsam::skewSymmetric(b_));
    }
    return gtsam::Vector1(wrap_pi(std::atan2(v.y(), v.x()) - z_));
  }
};

// ============================================================================
// Static calibration (as run_bledar): motors-off window from the start of the
// IMU log until 5 s before the first 1 s block with gyro std > 5x the median
// of the first 30 blocks. The gyro mean and the accel part along gravity are
// subtracted from all samples. Returns roll and pitch from levelling.
// ============================================================================

static void static_calibrate(Data& d, double g, double& roll, double& pitch,
                             double& t1) {
  const size_t N = d.t.size();
  std::vector<double> sd, tb;
  for (size_t i = 0; i < N;) {
    Eigen::Vector3d s = Eigen::Vector3d::Zero(), s2 = Eigen::Vector3d::Zero();
    size_t j = i;
    for (; j < N && d.t[j] < d.t[i] + 1.0; ++j) {
      s += d.w[j];
      s2 += d.w[j].cwiseAbs2();
    }
    const double n = static_cast<double>(j - i);
    sd.push_back(std::sqrt((s2 / n - (s / n).cwiseAbs2()).sum()));
    tb.push_back(d.t[i]);
    i = j;
  }
  std::vector<double> head(sd.begin(), sd.begin() + 30);
  std::nth_element(head.begin(), head.begin() + 15, head.end());
  size_t k = 0;
  while (k < sd.size() && sd[k] <= 5.0 * head[15]) ++k;
  const double t0 = d.t.front();
  t1 = (k < sd.size() ? tb[k] : d.t.back()) - 5.0;
  Eigen::Vector3d fs = Eigen::Vector3d::Zero(), ws = Eigen::Vector3d::Zero();
  size_t n = 0;
  for (size_t i = 0; i < N && d.t[i] <= t1; ++i) {
    fs += d.f[i];
    ws += d.w[i];
    ++n;
  }
  fs /= static_cast<double>(n);
  ws /= static_cast<double>(n);
  roll = std::atan2(-fs(1), -fs(2));
  pitch = std::atan2(fs(0), std::hypot(fs(1), fs(2)));
  const Eigen::Vector3d b_a = (fs.norm() - g) * fs.normalized();
  for (size_t i = 0; i < N; ++i) {
    d.f[i] -= b_a;
    d.w[i] -= ws;
  }
  const double r2dh = 180.0 / M_PI * 3600.0, mg = 9.80665e-3;
  printf("Static calib: window %.1f..%.1f s (motor start ~%.1f s)\n", t0, t1,
         t1 + 5.0);
  printf("  gyro bias [deg/h] = [%.2f %.2f %.2f]\n", ws(0) * r2dh,
         ws(1) * r2dh, ws(2) * r2dh);
  printf("  accel bias [mg]   = [%.3f %.3f %.3f] (along gravity only)\n",
         b_a(0) / mg, b_a(1) / mg, b_a(2) / mg);
  printf("  levelling roll %.2f pitch %.2f deg\n", roll * 180 / M_PI,
         pitch * 180 / M_PI);
}

// ============================================================================
// Main
// ============================================================================

int main(int argc, char** argv) {
  Options opts;
  if (!parse_args(argc, argv, opts)) return 1;
  const char* mode_tag[] = {"dfcs", "cs", "uwb", "gnss", "dfbaro"};
  const std::string tag = mode_tag[static_cast<int>(opts.mode)];

  Data d = load_data(opts.data_dir, opts.cs_offset, opts.uwb_offset,
                     !opts.cs_file.empty() ? opts.cs_file.c_str()
                     : opts.cs_raw         ? "cs_raw.csv"
                                           : "cs.csv",
                     opts.cs_raw && opts.cs_resolved, opts.cs_min_coh);
  for (auto& e : d.ev)
    if (e.src == Src::Head) e.z(0) -= deg2rad(opts.heading_offset_deg);
  const double g = normal_gravity_wgs84(deg2rad(opts.latitude_deg),
                                        opts.ellipsoid_height);

  // --- Geometry (body frame of the IMU, old R_bs = diag(-1, 1, -1)) ---
  // Antenna positions [m]: rear = moving base (position), front = rover.
  const Eigen::Vector3d l_rear(-0.310, 0.156, -0.300);
  const Eigen::Vector3d l_front(0.153, -0.019, -0.302);
  const Eigen::Vector3d baseline_b = l_front - l_rear;

  double roll0, pitch0, t_static_end;
  static_calibrate(d, g, roll0, pitch0, t_static_end);
  if (opts.start > t_static_end)
    printf("Note: start %.1f s is after the static window (%.1f s)\n",
           opts.start, t_static_end);
  if (opts.level_at_start) {
    Eigen::Vector3d fs = Eigen::Vector3d::Zero();
    int n = 0;
    for (size_t i = 0; i < d.t.size(); ++i)
      if (d.t[i] >= opts.start && d.t[i] < opts.start + 3.0) {
        fs += d.f[i];
        ++n;
      }
    fs /= n;
    roll0 = std::atan2(-fs(1), -fs(2));
    pitch0 = std::atan2(fs(0), std::hypot(fs(1), fs(2)));
    printf("Levelling at start (%d samples): roll %.2f pitch %.2f deg\n", n,
           roll0 * 180 / M_PI, pitch0 * 180 / M_PI);
  }

  // Initial yaw: mean dual-antenna heading over [start - 10, start], minus
  // the baseline yaw in the body frame.
  double sx = 0, sy = 0;
  for (const auto& e : d.ev)
    if (e.src == Src::Head && e.t >= opts.start - 10.0 && e.t <= opts.start) {
      sx += std::cos(e.z(0));
      sy += std::sin(e.z(0));
    }
  const double yaw0 =
      wrap_pi(std::atan2(sy, sx) - std::atan2(baseline_b.y(), baseline_b.x()));
  const gtsam::Rot3 R0 = gtsam::Rot3::Ypr(yaw0, pitch0, roll0);
  // Initial position: nearest fixed GNSS sample, moved to the IMU.
  Eigen::Vector3d p_gnss0 = Eigen::Vector3d::Zero();
  double best = 1e9;
  for (const auto& e : d.ev)
    if (e.src == Src::Gnss && std::abs(e.t - opts.start) < best) {
      best = std::abs(e.t - opts.start);
      p_gnss0 = e.z;
    }
  const gtsam::Point3 p0 = p_gnss0 - R0.matrix() * l_rear;
  printf("Initial: yaw %.2f deg, p [%.2f %.2f %.2f] (GNSS %.2f s away)\n",
         yaw0 * 180 / M_PI, p0.x(), p0.y(), p0.z(), best);

  // --- IMU parameters (STIM300, as run_bledar) ---
  const double vrw = 0.07, arw = 0.15;  // [m/s/sqrt(h)], [deg/sqrt(h)]
  const double sig_v = opts.acc_noise_scaling * vrw / 60.0;
  const double sig_w = opts.gyro_noise_scaling * deg2rad(arw / 60.0);
  // Bias random walk: Wiener PSD equal to a GM (tau = 3600 s, datasheet
  // bias instability) at 1 s, as run_bledar --bias cb.
  const double mg = 9.80665e-3, tau = 3600.0;
  const double B_g = 0.325 / 0.664, B_a = 0.04 / 0.664;  // [deg/h], [mg]
  const double s2_bg =
      2 * B_g * B_g * std::log(2.0) / M_PI * std::pow(deg2rad(1.0 / 3600), 2);
  const double s2_ba = 2 * B_a * B_a * std::log(2.0) / M_PI * mg * mg;
  auto p = gtsam::PreintegrationCombinedParams::MakeSharedD(g);
  p->accelerometerCovariance = gtsam::I_3x3 * sig_v * sig_v;
  p->gyroscopeCovariance = gtsam::I_3x3 * sig_w * sig_w;
  p->integrationCovariance = gtsam::I_3x3 * 1e-8;
  p->biasAccCovariance = gtsam::I_3x3 * s2_ba * (1 - std::exp(-2.0 / tau));
  p->biasOmegaCovariance = gtsam::I_3x3 * s2_bg * (1 - std::exp(-2.0 / tau));

  // --- Noise models ---
  auto gnss_noise = gtsam::noiseModel::Diagonal::Sigmas(gtsam::Vector3(
      opts.gnss_sigma_h, opts.gnss_sigma_h, opts.gnss_sigma_v));
  auto head_noise =
      gtsam::noiseModel::Isotropic::Sigma(1, deg2rad(opts.head_sigma_deg));
  auto cs_base = gtsam::noiseModel::Isotropic::Sigma(1, opts.cs_sigma);
  auto uwb_base = gtsam::noiseModel::Isotropic::Sigma(1, opts.uwb_sigma);
  auto baro_base = gtsam::noiseModel::Isotropic::Sigma(1, opts.baro_sigma);
  auto robust = [&](const gtsam::SharedNoiseModel& m) -> gtsam::SharedNoiseModel {
    if (opts.gm_c <= 0.0) return m;  // no kernel
    return gtsam::noiseModel::Robust::Create(
        gtsam::noiseModel::mEstimator::GemanMcClure::Create(opts.gm_c), m);
  };
  auto cs_noise = robust(cs_base),
       uwb_noise = robust(uwb_base), baro_noise = robust(baro_base);
  // Range tier scale of the DF and CS sigmas (--range-tiers).
  auto tier = [&](double r) {
    return r < opts.tier_r1 ? opts.tier_k[0]
                            : (r < opts.tier_r2 ? opts.tier_k[1] : opts.tier_k[2]);
  };
  auto sigma1 = [](double s) -> gtsam::SharedNoiseModel {
    return gtsam::noiseModel::Isotropic::Sigma(1, s);
  };

  // --- Barometer pressure bias (dfbaro): known-point bias against the IMU
  // height from GNSS (antenna height + l_rear.z, near level) in the last
  // 30 s before the handover; median over the samples. Height is local
  // (up from the origin, UWB anchor 1).
  using Baro = parnav::BaroFactorKnownPoint<gtsam::Pose3>;
  double baro_bias = 0.0;
  if (opts.mode == Mode::DfBaro) {
    std::vector<std::pair<double, double>> gh;  // (t, IMU height)
    for (const auto& e : d.ev)
      if (e.src == Src::Gnss) gh.emplace_back(e.t, -e.z(2) + l_rear.z());
    std::vector<double> b;
    for (const auto& e : d.ev) {
      if (e.src != Src::Baro || e.t < opts.handover - 30.0 || e.t >= opts.handover)
        continue;
      auto it = std::lower_bound(gh.begin(), gh.end(), std::make_pair(e.t, -1e300));
      if (it == gh.end() || it == gh.begin()) continue;
      const auto& a = *(it - 1);
      if (it->first - a.first > 1.5) continue;  // GNSS at 1 Hz
      const double h = a.second + (it->second - a.second) * (e.t - a.first) /
                                      (it->first - a.first);
      b.push_back(Baro::known_point_bias(e.z(0), h));
    }
    if (b.empty()) {
      std::cerr << "dfbaro: no baro and GNSS samples before the handover\n";
      return 1;
    }
    std::nth_element(b.begin(), b.begin() + b.size() / 2, b.end());
    baro_bias = b[b.size() / 2];
    printf("Baro pressure bias %.4f kPa (%zu samples)\n", baro_bias, b.size());
  }

  // --- Priors ---
  auto pose_prior = gtsam::noiseModel::Diagonal::Sigmas(
      (gtsam::Vector(6) << deg2rad(2), deg2rad(2), deg2rad(5), 0.5, 0.5, 1.0)
          .finished());
  Eigen::Vector3d v0 = Eigen::Vector3d::Zero();
  if (opts.v0_gnss) {
    const Event *a = nullptr, *b = nullptr;
    for (const auto& e : d.ev)
      if (e.src == Src::Gnss && e.t >= opts.start - 1.0 && e.t <= opts.start + 1.0) {
        if (!a) a = &e;
        b = &e;
      }
    if (!a || b->t - a->t < 0.5) {
      std::cerr << "--v0-gnss: no GNSS samples around the start\n";
      return 1;
    }
    v0 = (b->z - a->z) / (b->t - a->t);
    printf("Initial velocity from GNSS: [%.2f %.2f %.2f] m/s\n", v0(0), v0(1), v0(2));
  }
  auto vel_prior = gtsam::noiseModel::Isotropic::Sigma(3, opts.v0_gnss ? 0.3 : 0.1);
  // Bias prior after the static calibration (run_bledar defaults): gyro
  // 4 deg/h, accel x/y 50 mg, accel z 0.01 m/s^2.
  auto bias_prior = gtsam::noiseModel::Diagonal::Sigmas(
      (gtsam::Vector(6) << 50 * mg, 50 * mg, 0.01, deg2rad(4.0 / 3600),
       deg2rad(4.0 / 3600), deg2rad(4.0 / 3600))
          .finished());

  // --- Smoother ---
  gtsam::ISAM2Params isam_params;
  isam_params.relinearizeThreshold = 0.001;
  isam_params.findUnusedFactorSlots = true;
  // GTSAM 4.3.0 CHOLESKY throws Indeterminate on the combined IMU + bias
  // system; QR is robust (as run_bledar).
  isam_params.factorization = gtsam::ISAM2Params::QR;
  gtsam::IncrementalFixedLagSmoother smoother(opts.lag, isam_params);

  size_t i0 = 0;
  while (i0 + 1 < d.t.size() && d.t[i0] < opts.start) ++i0;
  const gtsam::Pose3 pose0(R0, p0);
  const gtsam::imuBias::ConstantBias bias0;
  {
    gtsam::NonlinearFactorGraph graph;
    gtsam::Values values;
    gtsam::FixedLagSmoother::KeyTimestampMap ts;
    graph.addPrior(X(0), pose0, pose_prior);
    graph.addPrior(V(0), v0, vel_prior);
    graph.addPrior(B(0), bias0, bias_prior);
    values.insert(X(0), pose0);
    values.insert(V(0), v0);
    values.insert(B(0), bias0);
    ts[X(0)] = ts[V(0)] = ts[B(0)] = d.t[i0];
    smoother.update(graph, values, ts);
  }

  // --- Output files ---
  std::ofstream out(opts.output_dir + "est_" + tag + ".csv");
  std::ofstream nis_out(opts.output_dir + "nis_" + tag + ".csv");
  if (!out || !nis_out) {
    std::cerr << "Could not open output files in " << opts.output_dir << "\n";
    return 1;
  }
  out << "time,pn,pe,pd,vn,ve,vd,roll,pitch,yaw,"
         "s_pn,s_pe,s_pd,s_vn,s_ve,s_vd,s_roll,s_pitch,s_yaw,"
         "ba_x,ba_y,ba_z,bg_x,bg_y,bg_z,aided\n";
  nis_out << "time,source,channel,innovation,S,nis\n";
  const char* src_name[] = {"gnss", "head", "df_az", "df_el", "cs", "uwb", "baro"};
  auto write_row = [&](double t, const gtsam::NavState& s,
                       const gtsam::imuBias::ConstantBias& b,
                       const gtsam::Matrix& Cx, const gtsam::Matrix& Cv,
                       bool aided) {
    const gtsam::Rot3 R = s.attitude();
    const Eigen::Vector3d sp = parnav::sigmaNed(R, Cx.block<3, 3>(3, 3));
    const Eigen::Vector3d sa = parnav::sigmaEuler(R, Cx.block<3, 3>(0, 0));
    const Eigen::Vector3d sv = Cv.diagonal().cwiseSqrt();
    const Eigen::Vector3d pp = s.position(), vv = s.velocity();
    char buf[1024];
    std::snprintf(buf, sizeof buf,
                  "%.6f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.6f,%.6f,%.6f,"
                  "%.4g,%.4g,%.4g,%.4g,%.4g,%.4g,%.4g,%.4g,%.4g,"
                  "%.4g,%.4g,%.4g,%.4g,%.4g,%.4g,%d\n",
                  t, pp.x(), pp.y(), pp.z(), vv.x(), vv.y(), vv.z(), R.roll(),
                  R.pitch(), R.yaw(), sp(0), sp(1), sp(2), sv(0), sv(1), sv(2),
                  sa(0), sa(1), sa(2), b.accelerometer()(0),
                  b.accelerometer()(1), b.accelerometer()(2), b.gyroscope()(0),
                  b.gyroscope()(1), b.gyroscope()(2), aided ? 1 : 0);
    out << buf;
  };

  // --- Loop ---
  gtsam::PreintegratedCombinedMeasurements pim(p, bias0);
  gtsam::NavState prev_state(pose0, gtsam::Vector3::Zero());
  gtsam::imuBias::ConstantBias prev_bias = bias0;
  size_t ie = 0;
  while (ie < d.ev.size() && d.ev[ie].t <= d.t[i0]) ++ie;
  int k = 0;
  double t_last_key = d.t[i0];
  size_t n_used[7] = {0, 0, 0, 0, 0, 0, 0};
  bool first_after_outage = false;
  const bool gate_cs = opts.cs_gate > 0.0;
  const double kAliasPeriod = 299792458.0 / (2.0 * 1e6);  // CS, df = 1 MHz
  struct PendingCs { double z; gtsam::Point3 p; int ch; bool known; };
  size_t n_cs_rejected = 0, n_cs_fast = 0;
  // --estimate-beacons: reflector states L(1..5) from the start, with a weak
  // prior at the initial guess.
  const bool est_bcn = opts.estimate_beacons && opts.mode == Mode::Cs;
  double t_bcn_out = -1e300;
  std::ofstream bcn_out;
  if (est_bcn) {
    bcn_out.open(opts.output_dir + "beacons_" + tag + ".csv");
    bcn_out << "time,link,n,e,d,s_n,s_e,s_d\n";
    std::ofstream bcn_init_out(opts.output_dir + "beacons_init_" + tag + ".csv");
    bcn_init_out << "link,n,e,d\n";
    std::mt19937 rng(opts.beacon_seed);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    auto bcn_prior =
        gtsam::noiseModel::Isotropic::Sigma(3, opts.beacon_prior_sigma);
    gtsam::NonlinearFactorGraph g0;
    gtsam::Values v0;
    gtsam::FixedLagSmoother::KeyTimestampMap ts0;
    for (int l = 1; l <= 5; ++l) {
      gtsam::Point3 pl = d.t_rn;
      if (opts.beacon_random) {
        const double r = opts.beacon_radius * std::sqrt(u(rng));
        const double a = 2.0 * M_PI * u(rng);
        pl += gtsam::Point3(r * std::cos(a), r * std::sin(a), 0.0);
      }
      printf("Beacon R%d initial guess [%.2f %.2f %.2f]\n", l, pl.x(), pl.y(),
             pl.z());
      bcn_init_out << l << "," << pl.x() << "," << pl.y() << "," << pl.z()
                   << "\n";
      v0.insert(L(l), pl);
      g0.addPrior(L(l), pl, bcn_prior);
      ts0[L(l)] = d.t[i0];
    }
    smoother.update(g0, v0, ts0);
  }

  for (size_t idx = i0 + 1; idx < d.t.size() && d.t[idx] <= opts.end; ++idx) {
    const double t = d.t[idx];
    pim.integrateMeasurement(d.f[idx], d.w[idx], t - d.t[idx - 1]);

    // Measurement factors that fire this tick: plain (for the NIS) and with
    // the robust kernel (for the graph).
    gtsam::NonlinearFactorGraph meas, meas_plain;
    std::vector<PendingCs> pending_cs;
    std::vector<std::pair<Src, int>> meas_id;
    const bool aided = t >= opts.handover;
    // gnss mode: inside the on part of the cycle after the handover?
    const bool gnss_on =
        opts.mode == Mode::Gnss && aided &&
        std::fmod(t - opts.handover, opts.gnss_on + opts.gnss_off) < opts.gnss_on;
    if (opts.mode == Mode::Gnss && aided && !gnss_on) first_after_outage = true;
    for (; ie < d.ev.size() && d.ev[ie].t <= t; ++ie) {
      const Event& e = d.ev[ie];
      const double z = e.z(0);
      const gtsam::Key key = X(k + 1);
      if (gnss_on && e.src == Src::Gnss && first_after_outage) {
        // First fix after an outage: GNSS NIS against the prediction.
        meas.add(gtsam::GPSFactorArm(key, e.z, l_rear, gnss_noise));
        meas_plain.add(gtsam::GPSFactorArm(key, e.z, l_rear, gnss_noise));
        meas_id.emplace_back(e.src, 0);
        n_used[0]++;
        first_after_outage = false;
        continue;
      }
      if (!aided || gnss_on) {
        if (e.src == Src::Gnss)
          meas.add(gtsam::GPSFactorArm(key, e.z, l_rear, gnss_noise));
        else if (e.src == Src::Head && !opts.no_heading)
          meas.add(HeadingFactor(key, z, baseline_b, head_noise));
        else if (est_bcn && e.src == Src::Cs) {
          using RgL = gtsam::RangeFactor<gtsam::Pose3, gtsam::Point3>;
          meas.add(RgL(key, L(e.ch), z, robust(cs_base)));
        } else continue;
        n_used[static_cast<int>(e.src)]++;
        continue;
      }
      using Az = parnav::AzimuthFactor<gtsam::Pose3>;
      using El = parnav::ElevationFactor<gtsam::Pose3>;
      using Rg = parnav::RangeFactor<gtsam::Pose3>;
      const bool df_mode = opts.mode == Mode::DfCs || opts.mode == Mode::DfBaro;
      if (e.src == Src::Cs && opts.cs_max_vr > 0.0 &&
          (opts.mode == Mode::Cs || (opts.mode == Mode::DfCs && e.ch == opts.dfcs_link))) {
        // Radial speed to the reflector from the last estimate.
        static const int anchor_of_link[6] = {0, 4, 3, 5, 2, 1};
        const gtsam::Point3 pl = opts.mode == Mode::DfCs && e.ch == 5
                                     ? d.t_rn
                                     : d.anchors[anchor_of_link[e.ch] - 1];
        const Eigen::Vector3d dp = prev_state.position() - pl;
        if (std::abs(prev_state.velocity().dot(dp)) >= opts.cs_max_vr * dp.norm()) {
          ++n_cs_fast;
          continue;
        }
      }
      const double k_gs = tier((prev_state.position() - d.t_rn).norm());
      if (df_mode && e.src == Src::DfAz) {
        const auto nb = sigma1(deg2rad(opts.df_az_sigma_deg) * k_gs);
        meas.add(Az(key, robust(nb), z, d.t_rn, d.R_rn));
        meas_plain.add(Az(key, nb, z, d.t_rn, d.R_rn));
      } else if (df_mode && e.src == Src::DfEl) {
        const auto nb = sigma1(deg2rad(opts.df_el_sigma_deg) * k_gs);
        meas.add(El(key, robust(nb), z, d.t_rn, d.R_rn));
        meas_plain.add(El(key, nb, z, d.t_rn, d.R_rn));
      } else if (gate_cs && e.src == Src::Cs &&
                 (opts.mode == Mode::Cs ||
                  (opts.mode == Mode::DfCs && e.ch == opts.dfcs_link))) {
        // Alias and gate at the keyframe, after the prediction.
        static const int anchor_of_link[6] = {0, 4, 3, 5, 2, 1};
        pending_cs.push_back({z, opts.mode == Mode::DfCs && e.ch == 5
                                     ? d.t_rn
                                     : d.anchors[anchor_of_link[e.ch] - 1],
                              e.ch, e.z(1) > 0.5});
        continue;
      } else if (opts.mode == Mode::DfCs && e.src == Src::Cs &&
                 e.ch == opts.dfcs_link) {
        // Reflector Rl is at UWB anchor a with cs_link_for_anchor = [5 4 2 1 3];
        // R5 is the ground station (t_rn).
        static const int anchor_of_link[6] = {0, 4, 3, 5, 2, 1};
        const gtsam::Point3 pl =
            e.ch == 5 ? d.t_rn : d.anchors[anchor_of_link[e.ch] - 1];
        const auto nb = sigma1(opts.cs_sigma * k_gs);
        meas.add(Rg(key, robust(nb), z, pl, d.R_rn));
        meas_plain.add(Rg(key, nb, z, pl, d.R_rn));
      } else if (est_bcn && e.src == Src::Cs) {
        using RgL = gtsam::RangeFactor<gtsam::Pose3, gtsam::Point3>;
        meas.add(RgL(key, L(e.ch), z, robust(cs_base)));
        meas_plain.add(RgL(key, L(e.ch), z, cs_base));
      } else if (opts.mode == Mode::Cs && e.src == Src::Cs) {
        // Reflector Rl is at UWB anchor a with cs_link_for_anchor = [5 4 2 1 3].
        static const int anchor_of_link[6] = {0, 4, 3, 5, 2, 1};
        const gtsam::Point3& pl = d.anchors[anchor_of_link[e.ch] - 1];
        meas.add(Rg(key, cs_noise, z, pl));
        meas_plain.add(Rg(key, cs_base, z, pl));
      } else if (opts.mode == Mode::DfBaro && e.src == Src::Baro) {
        meas.add(Baro(key, z, baro_bias, baro_noise));
        meas_plain.add(Baro(key, z, baro_bias, baro_base));
      } else if (opts.mode == Mode::Uwb && e.src == Src::Uwb) {
        const gtsam::Point3& pa = d.anchors[e.ch - 1];
        meas.add(Rg(key, uwb_noise, z, pa));
        meas_plain.add(Rg(key, uwb_base, z, pa));
      } else {
        continue;
      }
      meas_id.emplace_back(e.src, e.ch);
      n_used[static_cast<int>(e.src)]++;
    }
    if (meas.empty() && pending_cs.empty() && t - t_last_key < opts.key_dt)
      continue;

    // --- New keyframe: IMU factor and predicted values ---
    ++k;
    t_last_key = t;
    gtsam::NonlinearFactorGraph graph;
    gtsam::Values values;
    gtsam::FixedLagSmoother::KeyTimestampMap ts;
    graph.add(gtsam::CombinedImuFactor(X(k - 1), V(k - 1), X(k), V(k), B(k - 1),
                                       B(k), pim));
    const gtsam::NavState pred = pim.predict(prev_state, prev_bias);
    values.insert(X(k), pred.pose());
    values.insert(V(k), pred.v());
    values.insert(B(k), prev_bias);
    ts[X(k)] = ts[V(k)] = ts[B(k)] = t;
    if (est_bcn)
      for (int l = 1; l <= 5; ++l) ts[L(l)] = t;  // never marginalised
    try {
      if (!meas_plain.empty() || !pending_cs.empty()) {
        // Predicted pose and covariance (no measurement at k yet) -> NIS.
        smoother.update(graph, values, ts);
        const gtsam::Values est = smoother.calculateEstimate();
        const gtsam::Matrix P = smoother.marginalCovariance(X(k));
        for (size_t m = 0; m < meas_plain.size(); ++m) {
          auto f = std::dynamic_pointer_cast<gtsam::NoiseModelFactor>(
              meas_plain[m]);
          std::vector<gtsam::Matrix> H(f->size());
          const gtsam::Vector e = f->unwhitenedError(est, H);
          const gtsam::Vector sig = f->noiseModel()->sigmas();
          gtsam::Matrix Sm = H[0] * P * H[0].transpose() +
                             gtsam::Matrix(sig.cwiseAbs2().asDiagonal());
          // Pose-reflector range: add the reflector marginal (the
          // pose-reflector cross covariance is neglected).
          if (f->size() == 2)
            Sm += H[1] * smoother.marginalCovariance(f->keys()[1]) *
                  H[1].transpose();
          // Scalar: innovation and S; GNSS (3D): |e| and trace(S).
          const double ev = e.size() == 1 ? e(0) : e.norm();
          const double S = Sm.trace();
          const double nis = e.dot(Sm.ldlt().solve(e));
          char buf[256];
          std::snprintf(buf, sizeof buf, "%.6f,%s,%d,%.6g,%.6g,%.6g\n", t,
                        src_name[static_cast<int>(meas_id[m].first)],
                        meas_id[m].second, ev, S, nis);
          nis_out << buf;
        }
        // CS with nearest alias and NIS gate.
        const gtsam::Point3 p_pred = est.at<gtsam::Pose3>(X(k)).translation();
        for (const auto& c : pending_cs) {
          const double r_pred = (p_pred - c.p).norm();
          const double n_alias =
              c.known ? 0.0
                      : std::max(0.0, std::round((r_pred - c.z) / kAliasPeriod));
          const double zk = c.z + n_alias * kAliasPeriod;
          const double s_cs = opts.cs_sigma * tier(r_pred);
          const auto nb = sigma1(s_cs);
          parnav::RangeFactor<gtsam::Pose3> f(X(k), nb, zk, c.p);
          std::vector<gtsam::Matrix> H(1);
          const double e = f.unwhitenedError(est, H)(0);
          const double S = (H[0] * P * H[0].transpose())(0, 0) + s_cs * s_cs;
          const bool ok =
              e * e / S <= opts.cs_gate &&
              (c.known || opts.cs_gate_chance <= 0.0 ||
               2.0 * std::sqrt(opts.cs_gate * S) / kAliasPeriod <= opts.cs_gate_chance);
          if (ok) {
            meas.add(parnav::RangeFactor<gtsam::Pose3>(X(k), robust(nb), zk, c.p));
            n_used[static_cast<int>(Src::Cs)]++;
          } else {
            ++n_cs_rejected;
          }
          char buf[256];
          std::snprintf(buf, sizeof buf, "%.6f,%s,%d,%.6g,%.6g,%.6g\n", t,
                        ok ? "cs" : "cs_rejected", c.ch, e, S, e * e / S);
          nis_out << buf;
        }
        smoother.update(meas);
      } else {
        graph.add(meas);
        smoother.update(graph, values, ts);
      }
      const gtsam::Values result = smoother.calculateEstimate();
      prev_state = gtsam::NavState(result.at<gtsam::Pose3>(X(k)),
                                   result.at<gtsam::Vector3>(V(k)));
      prev_bias = result.at<gtsam::imuBias::ConstantBias>(B(k));
      write_row(t, prev_state, prev_bias, smoother.marginalCovariance(X(k)),
                smoother.marginalCovariance(V(k)), aided);
      if (est_bcn && t - t_bcn_out >= 1.0) {
        t_bcn_out = t;
        for (int l = 1; l <= 5; ++l) {
          const gtsam::Point3 pl = result.at<gtsam::Point3>(L(l));
          const gtsam::Vector3 sl =
              smoother.marginalCovariance(L(l)).diagonal().cwiseSqrt();
          char buf[256];
          std::snprintf(buf, sizeof buf, "%.3f,%d,%.4f,%.4f,%.4f,%.4g,%.4g,%.4g\n",
                        t, l, pl.x(), pl.y(), pl.z(), sl(0), sl(1), sl(2));
          bcn_out << buf;
        }
      }
    } catch (const std::exception& ex) {
      std::fprintf(stderr, "Exception at t=%.2f: %s\n", t, ex.what());
      return 2;
    }
    pim.resetIntegrationAndSetBias(prev_bias);
    if (k % 2000 == 0)
      printf("t=%.1f p=[%.1f %.1f %.1f]\n", t, prev_state.position().x(),
             prev_state.position().y(), prev_state.position().z());
  }
  if (opts.cs_max_vr > 0.0)
    printf("CS radial speed >= %.1f m/s: %zu rejected\n", opts.cs_max_vr, n_cs_fast);
  if (gate_cs) printf("CS gate %.2f: %zu accepted, %zu rejected\n", opts.cs_gate,
                      n_used[static_cast<int>(Src::Cs)], n_cs_rejected);
  printf("Mode %s: %d keyframes. Used: gnss %zu, head %zu, df %zu, cs %zu, "
         "uwb %zu, baro %zu\n",
         tag.c_str(), k, n_used[0], n_used[1], n_used[2], n_used[4], n_used[5],
         n_used[6]);
  printf("Wrote %sest_%s.csv and %snis_%s.csv\n", opts.output_dir.c_str(),
         tag.c_str(), opts.output_dir.c_str(), tag.c_str());
  return 0;
}
