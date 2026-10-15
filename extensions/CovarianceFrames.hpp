#pragma once

/// Convert marginal covariances to the frames of the logged errors.
///
/// GTSAM retracts on the right, X_true = X_est * Exp(xi). So the marginal
/// covariance of the attitude, of the Se23 velocity and position, and of the
/// Pose3 position is in the body frame (first order: p_true = p + R * rho,
/// R_true = R * Exp(theta)). The logged errors are NED positions/velocities
/// and ZYX Euler angles, so the 1-sigma values must be in those frames.

#include <gtsam/geometry/Rot3.h>

#include <Eigen/Core>
#include <cmath>

namespace parnav {

/// Jacobian of the ZYX Euler angles (roll, pitch, yaw) with respect to a
/// body-frame rotation perturbation: R * Exp(delta) has Euler angles
/// eul + T * delta (first order). Singular at pitch = +/-90 deg.
inline Eigen::Matrix3d eulerFromBodyJacobian(double roll, double pitch) {
  const double sr = std::sin(roll), cr = std::cos(roll);
  const double tp = std::tan(pitch), cp = std::cos(pitch);
  Eigen::Matrix3d T;
  T << 1.0, sr * tp, cr * tp,
       0.0, cr, -sr,
       0.0, sr / cp, cr / cp;
  return T;
}

/// Body-frame position or velocity covariance in NED: R * P_body * R^T.
inline Eigen::Matrix3d covNed(const gtsam::Rot3& R,
                              const Eigen::Matrix3d& P_body) {
  const Eigen::Matrix3d Rm = R.matrix();
  return Rm * P_body * Rm.transpose();
}

/// Body-frame attitude covariance in ZYX Euler angles: T * P_body * T^T.
inline Eigen::Matrix3d covEuler(const gtsam::Rot3& R,
                                const Eigen::Matrix3d& P_body) {
  const Eigen::Matrix3d T = eulerFromBodyJacobian(R.roll(), R.pitch());
  return T * P_body * T.transpose();
}

/// 1-sigma in NED of a body-frame position or velocity covariance.
inline Eigen::Vector3d sigmaNed(const gtsam::Rot3& R,
                                const Eigen::Matrix3d& P_body) {
  return covNed(R, P_body).diagonal().cwiseSqrt();
}

/// 1-sigma in ZYX Euler angles of a body-frame attitude covariance.
inline Eigen::Vector3d sigmaEuler(const gtsam::Rot3& R,
                                  const Eigen::Matrix3d& P_body) {
  return covEuler(R, P_body).diagonal().cwiseSqrt();
}

}  // namespace parnav
