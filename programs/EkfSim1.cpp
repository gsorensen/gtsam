/**
 * @file EkfSim1.cpp
 * @brief 15-state EKFs for Sim 1 of the paper (run_sim1.sh): ESKF-G and LIEKF.
 *
 * Both filters estimate NavState (R, p, v) and the IMU biases (b_acc, b_gyro;
 * CB, Wiener) and share the propagation: the closed-form constant-body-IMU
 * increment of NavStateImuEKF (the full increment of the smoother). They
 * differ only in the error definition:
 *   eskf  : the errors of MEKF.m in ins_mekf: R = R_hat * Exp(dtheta), p and
 *           v additive in the nav frame; with the MEKF attitude reset
 *           Jacobian I - 0.5 [dtheta]x.
 *   liekf : left-invariant error, X = X_hat * Exp(xi) on SE_2(3) (Barrau and
 *           Bonnabel, with the biases appended); full-order reset Jacobian
 *           blkdiag(J_r(dxi), I_6) (Maurer et al. 2025, eq. 32), off with
 *           --reset off.
 * State order [theta, p, v, b_acc, b_gyro] (liekf: [theta, rho, nu, ...]).
 * The transition and noise Jacobians are central differences of the discrete
 * dynamics in the error chart of each filter; IMU white noise enters through
 * the increment (variance sigma^2 / dt for each sample).
 *
 * The models and inputs are those of LongRangeFixedLagSmoother in
 * run_sim1.sh: --imu mems noise, CB bias PSD (GM variance at 1 s), prior
 * sigmas from the CSV, GNSS position at the aiding rate (NaN = outage),
 * initial errors drawn as the smoother does for --run and --init-att-sigma.
 * Output: the result CSV of the smoother with --full-cov, one row at each
 * aiding epoch (after the update; the prediction in a GNSS outage).
 *
 * Usage: EkfSim1 --filter {eskf|liekf} --input <csv> --output <csv>
 *                --run <n> --init-att-sigma r,p,y [--gnss-sigma h,v]
 *                [--reset {on|off}]
 */
#include <gtsam/navigation/NavState.h>
#include <gtsam/navigation/NavStateImuEKF.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using gtsam::Matrix3;
using gtsam::NavState;
using gtsam::Rot3;
using gtsam::Vector3;
using Vec15 = Eigen::Matrix<double, 15, 1>;
using Mat15 = Eigen::Matrix<double, 15, 15>;

namespace {

constexpr double kPi = 3.14159265358979323846;
double deg2rad(double d) { return d * kPi / 180.0; }
double ssa(double a) { return std::remainder(a, 2.0 * kPi); }

/// Filter state: navigation state and IMU biases.
struct State {
  NavState X;
  Vector3 ba = Vector3::Zero(), bg = Vector3::Zero();
};

enum class Filter { ESKF, LIEKF };

/// Retraction of the error chart of each filter.
State retract(Filter f, const State& s, const Vec15& d) {
  State out = s;
  if (f == Filter::ESKF) {
    out.X = NavState(s.X.attitude() * Rot3::Expmap(d.segment<3>(0)),
                     s.X.position() + d.segment<3>(3),
                     s.X.velocity() + d.segment<3>(6));
  } else {
    // NavState tangent order [theta, position, velocity].
    out.X = s.X * NavState::Expmap(d.head<9>());
  }
  out.ba += d.segment<3>(9);
  out.bg += d.segment<3>(12);
  return out;
}

/// Inverse of retract: error of b relative to a.
Vec15 local(Filter f, const State& a, const State& b) {
  Vec15 d;
  if (f == Filter::ESKF) {
    d.segment<3>(0) = Rot3::Logmap(a.X.attitude().between(b.X.attitude()));
    d.segment<3>(3) = b.X.position() - a.X.position();
    d.segment<3>(6) = b.X.velocity() - a.X.velocity();
  } else {
    d.head<9>() = NavState::Logmap(a.X.inverse() * b.X);
  }
  d.segment<3>(9) = b.ba - a.ba;
  d.segment<3>(12) = b.bg - a.bg;
  return d;
}

/// Covariance reset after s <- retract(s, dx): P <- G P G^T with
/// G = d local(s+, retract(s, dx + e)) / de at e = 0.
///   eskf : MEKF attitude reset I - 0.5 [dtheta]x (Sola, first order).
///   liekf: blkdiag(J_r(dxi), I_6), J_r the right Jacobian of SE_2(3).
Mat15 reset_jacobian(Filter f, const Vec15& dx) {
  Mat15 G = Mat15::Identity();
  if (f == Filter::ESKF) {
    G.block<3, 3>(0, 0) -= 0.5 * gtsam::skewSymmetric(dx.segment<3>(0));
  } else {
    gtsam::Matrix9 Jr;
    NavState::Expmap(dx.head<9>(), Jr);
    G.topLeftCorner<9, 9>() = Jr;
  }
  return G;
}

/// One IMU step: debiased increment, gravity and autonomous flow.
State propagate(const State& s, const Vector3& omega, const Vector3& f,
                const Vector3& g, double dt) {
  State out = s;
  out.X = gtsam::NavStateImuEKF::Dynamics(g, s.X, omega - s.bg, f - s.ba, dt);
  return out;
}

/// Minimal reader of the generator CSV (no header, NaN in the outages).
std::vector<std::vector<double>> read_csv(const std::string& file) {
  std::ifstream in(file);
  if (!in) throw std::runtime_error("Cannot open " + file);
  std::vector<std::vector<double>> rows;
  std::string line, cell;
  while (std::getline(in, line)) {
    std::vector<double> r;
    std::stringstream ss(line);
    while (std::getline(ss, cell, ',')) r.push_back(std::stod(cell));
    rows.push_back(std::move(r));
  }
  return rows;
}

Vector3 col3(const std::vector<double>& r, int i) {
  return Vector3(r[i], r[i + 1], r[i + 2]);
}

/// Body-rate to Euler-rate map (the frame of the logged attitude errors).
Matrix3 euler_from_body(double roll, double pitch) {
  Matrix3 T;
  T << 1.0, std::sin(roll) * std::tan(pitch), std::cos(roll) * std::tan(pitch),
      0.0, std::cos(roll), -std::sin(roll), 0.0,
      std::sin(roll) / std::cos(pitch), std::cos(roll) / std::cos(pitch);
  return T;
}

}  // namespace

int main(int argc, char* argv[]) {
  Filter filter = Filter::ESKF;
  std::string input, output;
  int run = 1;
  Vector3 att_sigma_deg = Vector3::Zero();
  double gnss_h = 1.5, gnss_v = 3.0;
  bool liekf_reset = true;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) throw std::runtime_error(a + " needs a value");
      return argv[++i];
    };
    if (a == "--filter") {
      const std::string v = next();
      if (v == "eskf") filter = Filter::ESKF;
      else if (v == "liekf") filter = Filter::LIEKF;
      else { std::cerr << "Unknown --filter " << v << "\n"; return 1; }
    } else if (a == "--input") {
      input = next();
    } else if (a == "--output") {
      output = next();
    } else if (a == "--run") {
      run = std::stoi(next());
    } else if (a == "--init-att-sigma") {
      if (std::sscanf(next().c_str(), "%lf,%lf,%lf", &att_sigma_deg(0),
                      &att_sigma_deg(1), &att_sigma_deg(2)) != 3) {
        std::cerr << "--init-att-sigma expects r,p,y [deg]\n";
        return 1;
      }
    } else if (a == "--gnss-sigma") {
      if (std::sscanf(next().c_str(), "%lf,%lf", &gnss_h, &gnss_v) != 2) {
        std::cerr << "--gnss-sigma expects h,v [m]\n";
        return 1;
      }
    } else if (a == "--reset") {
      const std::string v = next();
      if (v == "on") liekf_reset = true;
      else if (v == "off") liekf_reset = false;
      else { std::cerr << "Unknown --reset " << v << "\n"; return 1; }
    } else {
      std::cerr << "Usage: EkfSim1 --filter {eskf|liekf} --input <csv> "
                   "--output <csv> --run <n> --init-att-sigma r,p,y "
                   "[--gnss-sigma h,v] [--reset {on|off}]\n";
      return 1;
    }
  }
  if (input.empty() || output.empty() || att_sigma_deg.norm() == 0.0) {
    std::cerr << "--input, --output and --init-att-sigma are required\n";
    return 1;
  }

  // Generator CSV columns (0-based): pos 1-3, vel 4-6, quat (w,x,y,z) 7-10,
  // f 11-13, omega 14-16, b_acc 17-19, b_gyro 20-22, t 23, GNSS pos 24-26,
  // IMU rate 30, aiding rate 31, A_pos 32, A_vel 36, A_b_acc 45, A_b_ars 49.
  const auto D = read_csv(input);
  const size_t N = D.size();
  const auto& r0 = D[0];
  const double dt = 1.0 / r0[30];
  const int stride = static_cast<int>(std::lround(r0[30] / r0[31]));
  const double A_pos = r0[32], A_vel = r0[36];
  const double A_ba = r0[45], A_bg = r0[49];
  auto R_true = [&](size_t k) {
    return Rot3::Quaternion(D[k][7], D[k][8], D[k][9], D[k][10]);
  };

  // Noise of LongRangeFixedLagSmoother for --imu mems --bias cb.
  const double g0 = 9.81, tau = 300.0, t_eval = 1.0;
  const double sigma_v = 0.07 / 60.0;             // VRW [m/s/sqrt(s)]
  const double sigma_q = deg2rad(0.15 / 60.0);    // ARW [rad/sqrt(s)]
  const double sigma_b_acc =
      std::sqrt(A_ba * A_ba * (1.0 - std::exp(-2.0 * t_eval / tau)) / t_eval);
  const double sigma_b_ars =
      std::sqrt(A_bg * A_bg * (1.0 - std::exp(-2.0 * t_eval / tau)) / t_eval);
  const Vector3 g(0.0, 0.0, g0);

  // Initial errors: the draws of LongRangeFixedLagSmoother (same seed/order).
  const Vector3 att_sigma = att_sigma_deg * deg2rad(1.0);
  std::mt19937 gen(1000 + run);
  std::normal_distribution<double> nd;
  const Vector3 delta(att_sigma(0) * nd(gen), att_sigma(1) * nd(gen),
                      att_sigma(2) * nd(gen));
  const Vector3 dp = A_pos * Vector3(nd(gen), nd(gen), nd(gen));
  const Vector3 dv = A_vel * Vector3(nd(gen), nd(gen), nd(gen));
  State s;
  s.X = NavState(R_true(0) * Rot3::Expmap(delta), col3(r0, 1) + dp,
                 col3(r0, 4) + dv);
  printf("Initial attitude error (body) [deg]: %.2f %.2f %.2f\n",
         delta(0) / deg2rad(1.0), delta(1) / deg2rad(1.0),
         delta(2) / deg2rad(1.0));

  Mat15 P = Mat15::Zero();
  P.block<3, 3>(0, 0) = att_sigma.cwiseAbs2().asDiagonal();
  P.block<3, 3>(3, 3) = Matrix3::Identity() * A_pos * A_pos;
  P.block<3, 3>(6, 6) = Matrix3::Identity() * A_vel * A_vel;
  P.block<3, 3>(9, 9) = Matrix3::Identity() * A_ba * A_ba;
  P.block<3, 3>(12, 12) = Matrix3::Identity() * A_bg * A_bg;

  // IMU white noise per sample [omega, f] and bias random walk per step.
  Eigen::Matrix<double, 6, 6> Qu = Eigen::Matrix<double, 6, 6>::Zero();
  Qu.block<3, 3>(0, 0) = Matrix3::Identity() * sigma_q * sigma_q / dt;
  Qu.block<3, 3>(3, 3) = Matrix3::Identity() * sigma_v * sigma_v / dt;
  Mat15 Qb = Mat15::Zero();
  Qb.block<3, 3>(9, 9) = Matrix3::Identity() * sigma_b_acc * sigma_b_acc * dt;
  Qb.block<3, 3>(12, 12) = Matrix3::Identity() * sigma_b_ars * sigma_b_ars * dt;
  const Matrix3 R_gnss = Vector3(gnss_h * gnss_h, gnss_h * gnss_h,
                                 gnss_v * gnss_v).asDiagonal();
  const double eps = 1e-6;

  std::ofstream out(output);
  if (!out) { std::cerr << "Cannot open " << output << "\n"; return 1; }
  out << "t,pos_n,pos_e,pos_d,vel_n,vel_e,vel_d,roll,pitch,yaw,"
         "pos_err_n,pos_err_e,pos_err_d,vel_err_n,vel_err_e,vel_err_d,"
         "att_err_roll,att_err_pitch,att_err_yaw,"
         "acc_bias_err_x,acc_bias_err_y,acc_bias_err_z,"
         "gyro_bias_err_x,gyro_bias_err_y,gyro_bias_err_z,"
         "sig3_roll,sig3_pitch,sig3_yaw,sig3_pos_n,sig3_pos_e,sig3_pos_d,"
         "sig3_vel_n,sig3_vel_e,sig3_vel_d,sig3_ab_x,sig3_ab_y,sig3_ab_z,"
         "sig3_gb_x,sig3_gb_y,sig3_gb_z,gnss";
  for (const char* b : {"att", "vel", "pos"})
    for (const char* c : {"00", "01", "02", "11", "12", "22"})
      out << ",cov_" << b << "_" << c;
  out << "\n";

  for (size_t k = 1; k < N; ++k) {
    const Vector3 omega = col3(D[k], 14), f = col3(D[k], 11);
    // Transition and noise Jacobians: central differences in the chart.
    const State s_next = propagate(s, omega, f, g, dt);
    Mat15 F;
    for (int j = 0; j < 15; ++j) {
      Vec15 e = Vec15::Zero();
      e(j) = eps;
      F.col(j) = (local(filter, s_next, propagate(retract(filter, s, e), omega, f, g, dt)) -
                  local(filter, s_next, propagate(retract(filter, s, -e), omega, f, g, dt))) /
                 (2.0 * eps);
    }
    Eigen::Matrix<double, 15, 6> G;
    for (int j = 0; j < 6; ++j) {
      Vector3 dw = Vector3::Zero(), df = Vector3::Zero();
      (j < 3 ? dw(j) : df(j - 3)) = eps;
      G.col(j) = (local(filter, s_next, propagate(s, omega + dw, f + df, g, dt)) -
                  local(filter, s_next, propagate(s, omega - dw, f - df, g, dt))) /
                 (2.0 * eps);
    }
    s = s_next;
    P = F * P * F.transpose() + G * Qu * G.transpose() + Qb;
    P = 0.5 * (P + P.transpose());

    if ((k + 1) % stride != 0) continue;  // aiding epoch (generator: mod(k,stride))
    const Vector3 z = col3(D[k], 24);
    const bool gnss = z.allFinite();
    if (gnss) {
      Eigen::Matrix<double, 3, 15> H;
      for (int j = 0; j < 15; ++j) {
        Vec15 e = Vec15::Zero();
        e(j) = eps;
        H.col(j) = (retract(filter, s, e).X.position() -
                    retract(filter, s, -e).X.position()) / (2.0 * eps);
      }
      const Matrix3 S = H * P * H.transpose() + R_gnss;
      const Eigen::Matrix<double, 15, 3> K = P * H.transpose() * S.inverse();
      const Vec15 dx = K * (z - s.X.position());
      const Mat15 IKH = Mat15::Identity() - K * H;
      P = IKH * P * IKH.transpose() + K * R_gnss * K.transpose();
      s = retract(filter, s, dx);
      if (filter == Filter::ESKF || liekf_reset) {
        const Mat15 G = reset_jacobian(filter, dx);
        P = G * P * G.transpose();
      }
    }

    // Log in the frames of the smoother: attitude errors and covariance in
    // Euler angles (from the body-frame covariance), position and velocity
    // in NED (liekf: the body-frame rho/nu blocks rotated with R_hat).
    const Rot3 Re = s.X.attitude(), Rt = R_true(k);
    const Matrix3 T = euler_from_body(Re.roll(), Re.pitch());
    const Matrix3 C_att = T * P.block<3, 3>(0, 0) * T.transpose();
    Matrix3 C_pos = P.block<3, 3>(3, 3), C_vel = P.block<3, 3>(6, 6);
    if (filter == Filter::LIEKF) {
      C_pos = Re.matrix() * C_pos * Re.matrix().transpose();
      C_vel = Re.matrix() * C_vel * Re.matrix().transpose();
    }
    const Vector3 pe = s.X.position() - col3(D[k], 1);
    const Vector3 ve = s.X.velocity() - col3(D[k], 4);
    const Vector3 ae(ssa(Re.roll() - Rt.roll()), ssa(Re.pitch() - Rt.pitch()),
                     ssa(Re.yaw() - Rt.yaw()));
    const Vector3 abe = s.ba - col3(D[k], 17), gbe = s.bg - col3(D[k], 20);
    auto s3 = [](const Matrix3& C) { return Vector3(3.0 * C.diagonal().cwiseSqrt()); };
    const Vector3 s_att = s3(C_att), s_pos = s3(C_pos), s_vel = s3(C_vel);
    const Vector3 s_ab = s3(P.block<3, 3>(9, 9)), s_gb = s3(P.block<3, 3>(12, 12));
    char buf[2048];
    snprintf(buf, sizeof(buf),
             "%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,"
             "%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,"
             "%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,"
             "%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%d",
             D[k][23], s.X.position().x(), s.X.position().y(),
             s.X.position().z(), s.X.velocity().x(), s.X.velocity().y(),
             s.X.velocity().z(), Re.roll(), Re.pitch(), Re.yaw(), pe.x(),
             pe.y(), pe.z(), ve.x(), ve.y(), ve.z(), ae.x(), ae.y(), ae.z(),
             abe.x(), abe.y(), abe.z(), gbe.x(), gbe.y(), gbe.z(), s_att.x(),
             s_att.y(), s_att.z(), s_pos.x(), s_pos.y(), s_pos.z(), s_vel.x(),
             s_vel.y(), s_vel.z(), s_ab.x(), s_ab.y(), s_ab.z(), s_gb.x(),
             s_gb.y(), s_gb.z(), gnss ? 1 : 0);
    out << buf;
    for (const Matrix3* C : {&C_att, static_cast<const Matrix3*>(&C_vel),
                              static_cast<const Matrix3*>(&C_pos)})
      for (auto [i, j] : {std::pair{0, 0}, {0, 1}, {0, 2}, {1, 1}, {1, 2}, {2, 2}}) {
        snprintf(buf, sizeof(buf), ",%.9e", (*C)(i, j));
        out << buf;
      }
    out << "\n";
  }
  printf("Wrote %s\n", output.c_str());
  return 0;
}
