/**
 * @file EkfBledar.cpp
 * @brief 15-state EKFs (LIEKF and ESKF) on the BLEDAR data, from the input
 *        files of run_bledar --export-ekf.
 *
 * The filters are those of EkfSim1: NavState (R, p, v) and the IMU biases
 * (b_acc, b_gyro; CB, Wiener), the closed-form constant-body-IMU increment of
 * NavStateImuEKF for the propagation, and central-difference Jacobians in the
 * error chart of each filter:
 *   liekf : left-invariant error, X = X_hat * Exp(xi) on SE_2(3) (Barrau and
 *           Bonnabel, with the biases appended); full-order reset Jacobian
 *           blkdiag(J_r(dxi), I_6) (Maurer et al. 2025, eq. 32), off with
 *           --reset off.
 *   eskf  : MEKF errors, R = R_hat * Exp(dtheta), p and v additive in NED;
 *           MEKF attitude reset Jacobian I - 0.5 [dtheta]x.
 * IMU white noise enters through the increment (variance sigma^2 / dt for
 * each sample), the bias random walk with q * dt for each sample.
 *
 * Inputs (run_bledar --export-ekf <prefix>):
 *   <prefix>_data.csv   : t, f, w (after the calibrations and the decimation,
 *                         nu_rot = 0), gnss (1 = use), RTK position (NaN if
 *                         none; also in the outages, for the error), df
 *                         (1 = use), azimuth, elevation, cs (1 = use), range
 *   <prefix>_params.csv : gravity, initial state and sigmas, IMU noise, bias
 *                         PSD, GNSS sigma, PARS geometry (NED <- radio) and
 *                         sigmas, natural-test threshold k_nt of the smoother
 * PARS updates: sequential scalar updates (azimuth, elevation, range) with
 * the measurement models of the AzimuthFactor, ElevationFactor and
 * RangeFactor; an update with nu^2 / S > k_nt is rejected (natural test).
 * Output: the result CSV of run_bledar (position error against the RTK
 * interpolated to each row; velocity, attitude and bias errors zero; 3-sigma
 * in NED and ZYX Euler angles), one row each --output-stride IMU samples.
 *
 * Usage: EkfBledar --filter {liekf|eskf} --input <prefix> --output <csv>
 *                  [--nu-rot c] [--output-stride N] [--reset {on|off}]
 */
#include <gtsam/navigation/NavState.h>
#include <gtsam/navigation/NavStateImuEKF.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "CovarianceFrames.hpp"
#include "utils.hpp"

using gtsam::Matrix3;
using gtsam::NavState;
using gtsam::Rot3;
using gtsam::Vector3;
using Vec15 = Eigen::Matrix<double, 15, 1>;
using Mat15 = Eigen::Matrix<double, 15, 15>;

namespace {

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

/// CSV with one header row; "NaN" cells are read as NaN.
std::vector<std::vector<double>> read_csv(const std::string& file,
                                          std::vector<std::string>* header) {
  std::ifstream in(file);
  if (!in) throw std::runtime_error("Cannot open " + file);
  std::vector<std::vector<double>> rows;
  std::string line, cell;
  std::getline(in, line);
  if (header) {
    std::stringstream ss(line);
    while (std::getline(ss, cell, ',')) header->push_back(cell);
  }
  while (std::getline(in, line)) {
    std::vector<double> r;
    std::stringstream ss(line);
    while (std::getline(ss, cell, ',')) r.push_back(std::stod(cell));
    rows.push_back(std::move(r));
  }
  return rows;
}

}  // namespace

int main(int argc, char* argv[]) {
  Filter filter = Filter::LIEKF;
  std::string input, output;
  double nu_rot = 0.0;
  int stride = 1;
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
    } else if (a == "--nu-rot") {
      nu_rot = std::stod(next());
    } else if (a == "--output-stride") {
      stride = std::stoi(next());
    } else if (a == "--reset") {
      const std::string v = next();
      if (v == "on") liekf_reset = true;
      else if (v == "off") liekf_reset = false;
      else { std::cerr << "Unknown --reset " << v << "\n"; return 1; }
    } else {
      std::cerr << "Usage: EkfBledar --filter {liekf|eskf} --input <prefix> "
                   "--output <csv> [--nu-rot c] [--output-stride N] "
                   "[--reset {on|off}]\n";
      return 1;
    }
  }
  if (input.empty() || output.empty()) {
    std::cerr << "--input and --output are required\n";
    return 1;
  }

  // Parameters of the smoother.
  std::vector<std::string> names;
  const auto prow = read_csv(input + "_params.csv", &names).at(0);
  std::map<std::string, double> P_;
  for (size_t i = 0; i < names.size(); ++i) P_[names[i]] = prow[i];
  auto par = [&](const char* k) { return P_.at(k); };
  auto par3 = [&](const char* a, const char* b, const char* c) {
    return Vector3(par(a), par(b), par(c));
  };
  const Vector3 g(0.0, 0.0, par("g"));
  const auto D = read_csv(input + "_data.csv", nullptr);
  const size_t N = D.size();
  auto col3 = [&](size_t k, int i) {
    return Vector3(D[k][i], D[k][i + 1], D[k][i + 2]);
  };

  State s;
  s.X = NavState(Rot3::Quaternion(par("qw"), par("qx"), par("qy"), par("qz")),
                 par3("pn", "pe", "pd"), par3("vn", "ve", "vd"));
  Vec15 p0;
  p0 << par("sig_att_r"), par("sig_att_p"), par("sig_att_y"), par("sig_pos_h"),
      par("sig_pos_h"), par("sig_pos_d"), par("sig_vel"), par("sig_vel"),
      par("sig_vel"), par("sig_ba_xy"), par("sig_ba_xy"), par("sig_ba_z"),
      par("sig_bg"), par("sig_bg"), par("sig_bg");
  Mat15 P = p0.cwiseAbs2().asDiagonal();
  const Vector3 sig_o = par3("sig_o_x", "sig_o_y", "sig_o_z");
  const Vector3 sig_v = par3("sig_v_x", "sig_v_y", "sig_v_z");
  const double q_ba = par("q_ba"), q_bg = par("q_bg");
  const double gh = par("gnss_h"), gv = par("gnss_v");
  const Matrix3 R_gnss = Vector3(gh * gh, gh * gh, gv * gv).asDiagonal();
  const double eps = 1e-6;
  // PARS geometry and noise (only in a PARS export).
  const bool has_pars = P_.count("k_nt") > 0;
  Matrix3 R_rn = Matrix3::Identity();
  Vector3 t_rn = Vector3::Zero();
  double sig_pars[3] = {0, 0, 0}, k_nt = 0.0;
  if (has_pars) {
    R_rn << par("r11"), par("r12"), par("r13"), par("r21"), par("r22"),
        par("r23"), par("r31"), par("r32"), par("r33");
    t_rn = par3("tn", "te", "td");
    sig_pars[0] = par("sig_az");
    sig_pars[1] = par("sig_el");
    sig_pars[2] = par("sig_ra");
    k_nt = par("k_nt");
  }
  // PARS measurement m (0 azimuth, 1 elevation, 2 range) at a position.
  auto h_pars = [&](int m, const Vector3& p) {
    const Vector3 q = R_rn.transpose() * (p - t_rn);
    if (m == 0) return std::atan2(q.y(), q.x());
    if (m == 1) return std::atan2(-q.z(), q.head<2>().norm());
    return q.norm();
  };
  int n_pars = 0, n_rej = 0;

  // RTK samples (the truth for the position error).
  std::vector<double> rt;
  std::vector<Vector3> rp;
  for (size_t k = 0; k < N; ++k)
    if (std::isfinite(D[k][8])) {
      rt.push_back(D[k][0]);
      rp.push_back(col3(k, 8));
    }
  auto rtk_at = [&](double tq) -> Vector3 {
    if (tq <= rt.front()) return rp.front();
    if (tq >= rt.back()) return rp.back();
    const size_t j = std::upper_bound(rt.begin(), rt.end(), tq) - rt.begin();
    const double a = (tq - rt[j - 1]) / (rt[j] - rt[j - 1]);
    return (1.0 - a) * rp[j - 1] + a * rp[j];
  };

  std::ofstream out(output);
  if (!out) { std::cerr << "Cannot open " << output << "\n"; return 1; }
  out << "t,pos_n,pos_e,pos_d,vel_n,vel_e,vel_d,roll,pitch,yaw,"
         "pos_err_n,pos_err_e,pos_err_d,vel_err_n,vel_err_e,vel_err_d,"
         "att_err_roll,att_err_pitch,att_err_yaw,"
         "acc_bias_err_x,acc_bias_err_y,acc_bias_err_z,"
         "gyro_bias_err_x,gyro_bias_err_y,gyro_bias_err_z,"
         "sig3_roll,sig3_pitch,sig3_yaw,sig3_pos_n,sig3_pos_e,sig3_pos_d,"
         "sig3_vel_n,sig3_vel_e,sig3_vel_d,sig3_ab_x,sig3_ab_y,sig3_ab_z,"
         "sig3_gb_x,sig3_gb_y,sig3_gb_z\n";
  auto log_row = [&](size_t k) {
    const Rot3 Re = s.X.attitude();
    const Vector3 sa = parnav::sigmaEuler(Re, P.block<3, 3>(0, 0));
    Vector3 sp, sv;
    if (filter == Filter::LIEKF) {
      sp = parnav::sigmaNed(Re, P.block<3, 3>(3, 3));
      sv = parnav::sigmaNed(Re, P.block<3, 3>(6, 6));
    } else {
      sp = P.block<3, 3>(3, 3).diagonal().cwiseSqrt();
      sv = P.block<3, 3>(6, 6).diagonal().cwiseSqrt();
    }
    const Vector3 pe = s.X.position() - rtk_at(D[k][0]);
    char buf[1024];
    snprintf(buf, sizeof(buf),
             "%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,"
             "%.6f,%.6f,%.6f,0,0,0,0,0,0,0,0,0,0,0,0,"
             "%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,0,0,0,0,0,0\n",
             D[k][0], s.X.position().x(), s.X.position().y(),
             s.X.position().z(), s.X.velocity().x(), s.X.velocity().y(),
             s.X.velocity().z(), Re.roll(), Re.pitch(), Re.yaw(), pe.x(),
             pe.y(), pe.z(), 3 * sa.x(), 3 * sa.y(), 3 * sa.z(), 3 * sp.x(),
             3 * sp.y(), 3 * sp.z(), 3 * sv.x(), 3 * sv.y(), 3 * sv.z());
    out << buf;
  };
  log_row(0);

  Eigen::Matrix<double, 6, 6> Qu = Eigen::Matrix<double, 6, 6>::Zero();
  for (size_t k = 1; k < N; ++k) {
    const double dt = D[k][0] - D[k - 1][0];
    const Vector3 omega = col3(k, 4);
    const Vector3 f = col3(k, 1) + 0.5 * nu_rot * dt * omega.cross(col3(k, 1));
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
    Qu.diagonal() << sig_o.cwiseAbs2() / dt, sig_v.cwiseAbs2() / dt;
    s = s_next;
    P = F * P * F.transpose() + G * Qu * G.transpose();
    P.block<3, 3>(9, 9) += Matrix3::Identity() * q_ba * dt;
    P.block<3, 3>(12, 12) += Matrix3::Identity() * q_bg * dt;
    P = 0.5 * (P + P.transpose());

    if (D[k][7] != 0.0) {  // GNSS position update
      const Vector3 z = col3(k, 8);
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
    // PARS updates: azimuth and elevation (DF), range (CS), one at a time.
    const bool use_df = has_pars && D[k][11] != 0.0;
    const bool use_cs = has_pars && D[k][14] != 0.0;
    for (int m = 0; m < 3; ++m) {
      if ((m < 2 && !use_df) || (m == 2 && !use_cs)) continue;
      const double z = D[k][m < 2 ? 12 + m : 15];
      Eigen::Matrix<double, 1, 15> H;
      for (int j = 0; j < 15; ++j) {
        Vec15 e = Vec15::Zero();
        e(j) = eps;
        H(j) = parnav::ssa(h_pars(m, retract(filter, s, e).X.position()) -
                           h_pars(m, retract(filter, s, -e).X.position())) /
               (2.0 * eps);
      }
      const double r = sig_pars[m] * sig_pars[m];
      double nu = z - h_pars(m, s.X.position());
      if (m < 2) nu = parnav::ssa(nu);
      const double S = (H * P * H.transpose())(0, 0) + r;
      ++n_pars;
      if (nu * nu / S > k_nt) {  // natural test
        ++n_rej;
        continue;
      }
      const Vec15 K = P * H.transpose() / S;
      const Vec15 dx = K * nu;
      const Mat15 IKH = Mat15::Identity() - K * H;
      P = IKH * P * IKH.transpose() + K * r * K.transpose();
      s = retract(filter, s, dx);
      if (filter == Filter::ESKF || liekf_reset) {
        const Mat15 G = reset_jacobian(filter, dx);
        P = G * P * G.transpose();
      }
    }
    if (k % stride == 0) log_row(k);
  }
  if (has_pars)
    printf("PARS updates: %d, rejected by the natural test: %d\n", n_pars,
           n_rej);
  printf("Final position: [%.4f, %.4f, %.4f]\nWrote %s\n", s.X.position().x(),
         s.X.position().y(), s.X.position().z(), output.c_str());
  return 0;
}
