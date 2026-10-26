/* ----------------------------------------------------------------------------
 * GTSAM Copyright 2010, Georgia Tech Research Corporation,
 * Atlanta, Georgia 30332-0415
 * All Rights Reserved
 * See LICENSE for the license information
 * -------------------------------------------------------------------------- */

/**
 *  @file   PreintegrationSE23Base.h
 *  @brief  SE_2(3) sibling of PreintegrationBase (Barrau ordering).
 *
 *  State type is gtsam::Se23 with (R, v, p) storage and
 *  tangent ordering [theta(3), nu(3), rho(3)].  Kept separate from
 *  PreintegrationBase<Bias> so that the legacy NavState-based factors
 *  (ImuFactor, ImuFactor2, CombinedImuFactor) remain untouched.
 */

#pragma once

#include <gtsam/geometry/ExtendedPose3.h>
#include <gtsam/navigation/ImuBias.h>
#include <gtsam/navigation/PreintegrationParams.h>

#include <functional>
#include <iosfwd>
#include <memory>
#include <optional>
#include <ostream>
#include <string>
#include <utility>

namespace gtsam {

/**
 * Base class for SE_2(3) IMU preintegration. Mirrors PreintegrationBase
 * but operates on Se23 (Barrau ordering).
 */
template <typename Bias = imuBias::ConstantBias>
class GTSAM_EXPORT PreintegrationSE23Base {
 public:
  using Params = PreintegrationParams;

  PreintegrationSE23Base(const std::shared_ptr<Params>& p,
                         const Bias& biasHat = Bias())
      : p_(p), biasHat_(biasHat), deltaTij_(0.0) {}

 protected:
  std::shared_ptr<Params> p_;
  Bias biasHat_;       ///< Bias used during preintegration
  double deltaTij_;    ///< Total integration time from i to j

  /// Gravity along the nominal path (see setGravityAlongPath()). Not
  /// serialized.
  std::optional<Se23> nominalStart_;  ///< nominal state at time i
  std::function<Vector3(const Point3&)> gravity_;  ///< gamma(r), nav frame
  std::function<Matrix3(const Point3&)> gravityGradient_;  ///< d(gamma)/dr
  Vector3 gravityV_ = Vector3::Zero();  ///< velocity part of W
  Vector3 gravityP_ = Vector3::Zero();  ///< position part of W
  /// d(gravityV_)/d(xi), d(gravityP_)/d(xi), xi = Local(nominalStart_, X_i)
  Eigen::Matrix<double, 3, 9> gravityVJ_ = Eigen::Matrix<double, 3, 9>::Zero();
  Eigen::Matrix<double, 3, 9> gravityPJ_ = Eigen::Matrix<double, 3, 9>::Zero();

  /// Gravity of one IMU step, its derivative d(gamma)/d(xi), and the body
  /// gravity gradient R^T d(gamma)/dr R at the nominal state (zero without a
  /// gradient), which couples the position error into the velocity error in
  /// the covariance transition.
  struct GravityStep {
    Vector3 gamma = Vector3::Zero();
    Eigen::Matrix<double, 3, 9> dGamma_dXi = Eigen::Matrix<double, 3, 9>::Zero();
    Matrix3 bodyGradient = Matrix3::Zero();
  };

  PreintegrationSE23Base() : deltaTij_(0.0) {}
  virtual ~PreintegrationSE23Base() = default;

  /// Clear the gravity along the nominal path (call in resetIntegration()).
  void resetGravityAlongPath() {
    nominalStart_.reset();
    gravity_ = nullptr;
    gravityGradient_ = nullptr;
    gravityV_.setZero();
    gravityP_.setZero();
    gravityVJ_.setZero();
    gravityPJ_.setZero();
  }

  /// Gravity at the nominal position at the current time (start of the next
  /// step), and its derivative with respect to xi (zero without a gradient).
  /// Zero if the gravity along the nominal path is not set.
  GravityStep nominalGravity() const;

  /// Add one step of duration dt with constant gravity to W and its
  /// derivative with respect to xi.
  void accumulateGravity(const GravityStep& gamma, double dt);

 public:
  /// @name Basic utilities
  /// @{

  virtual void resetIntegration() = 0;

  void resetIntegrationAndSetBias(const Bias& biasHat) {
    biasHat_ = biasHat;
    resetIntegration();
  }

  bool matchesParamsWith(const PreintegrationSE23Base& other) const {
    return p_.get() == other.p_.get();
  }

  const std::shared_ptr<Params>& params() const { return p_; }
  Params& p() const { return *p_; }

  /**
   * Gravity along the nominal path, for long intervals in a rotating frame
   * (e.g. ECEF). Each IMU step uses gravity(r) at the nominal position at
   * the start of the step, predicted from nominalStart with biasHat. The
   * world-frame gravity part of W is accumulated step by step, so predict()
   * keeps the form P(W * Phi_t(L(X_i)) * Delta), with gravity as a known
   * time signal. p().n_gravity is then not used. resetIntegration() clears
   * this; call it again after each reset.
   *
   * With a gravity gradient d(gamma)/dr, W is also coupled to the state at
   * time i to first order: W(X_i) = W + dW/dxi * xi, xi =
   * Local(nominalStart, X_i). The derivative follows the nominal path,
   * including the feedback of gravity on the path (the Schuler loop).
   */
  void setGravityAlongPath(
      const Se23& nominalStart,
      const std::function<Vector3(const Point3&)>& gravity,
      const std::function<Matrix3(const Point3&)>& gravityGradient = nullptr) {
    nominalStart_ = nominalStart;
    gravity_ = gravity;
    gravityGradient_ = gravityGradient;
    gravityV_.setZero();
    gravityP_.setZero();
    gravityVJ_.setZero();
    gravityPJ_.setZero();
  }

  bool gravityAlongPath() const { return nominalStart_.has_value(); }

  /// @}
  /// @name Instance variables access
  /// @{

  const Bias& biasHat() const { return biasHat_; }
  double deltaTij() const { return deltaTij_; }

  virtual Se23 deltaXij() const = 0;
  virtual Rot3 deltaRij() const = 0;
  virtual Vector3 deltaVij() const = 0;
  virtual Vector3 deltaPij() const = 0;

  Vector6 biasHatVector() const { return biasHat_.vector(); }

  /// @}
  /// @name Testable
  /// @{

  virtual void print(const std::string& s = "") const;

  /// @}
  /// @name Main functionality
  /// @{

  /**
   * Compensate for non-identity body_P_sensor (rotation + centrifugal acc).
   * Shared with the NavState preintegrator — same formulae, SE_2(3) is
   * irrelevant to this correction.
   */
  std::pair<Vector3, Vector3> correctMeasurementsBySensorPose(
      const Vector3& unbiasedAcc, const Vector3& unbiasedOmega,
      OptionalJacobian<3, 3> correctedAcc_H_unbiasedAcc = {},
      OptionalJacobian<3, 3> correctedAcc_H_unbiasedOmega = {},
      OptionalJacobian<3, 3> correctedOmega_H_unbiasedOmega = {}) const;

  /// Advance the integration with a new IMU sample. Optionally outputs the
  /// bias/sensor-corrected specific force and angular rate (f_hat, w_hat) used
  /// this step, which the covariance path needs to build the continuous F_c.
  virtual void update(const Vector3& measuredAcc, const Vector3& measuredOmega,
                      const double dt, Matrix9* A, Matrix93* B, Matrix93* C,
                      Vector3* correctedAcc = nullptr,
                      Vector3* correctedOmega = nullptr) = 0;

  /// Convenience overload without Jacobian outputs.
  virtual void integrateMeasurement(const Vector3& measuredAcc,
                                    const Vector3& measuredOmega,
                                    const double dt);

  /// Given the estimate of the bias, return a 9-vector tangent [theta, nu, rho]
  /// summarising the preintegrated IMU measurements so far.
  virtual Vector9 biasCorrectedDelta(const Bias& bias_i,
                                     OptionalJacobian<9, 6> H = {}) const = 0;

  /// Predict state at time j on SE_2(3). If p().omegaCoriolis is set, the
  /// navigation frame rotates at that constant rate (e.g. ECEF) and
  /// p().n_gravity must be the gravitation only.
  Se23 predict(const Se23& state_i, const Bias& bias_i,
                        OptionalJacobian<9, 9> H1 = {},
                        OptionalJacobian<9, 6> H2 = {}) const;

  /// Rotating-frame part of predict(): P(W * Phi_t(L(X_i)) * Delta).
  /// H1 = d(X_pred)/d(X_i), H2 = d(X_pred)/d(Delta).
  Se23 predictRotating(const Se23& state_i, const Se23& Delta,
                       const Vector3& omega, OptionalJacobian<9, 9> H1 = {},
                       OptionalJacobian<9, 9> H2 = {}) const;

  /// Compute the 9-vector residual in SE_2(3) tangent (Barrau ordering).
  Vector9 computeError(const Se23& state_i,
                       const Se23& state_j, const Bias& bias_i,
                       OptionalJacobian<9, 9> H1, OptionalJacobian<9, 9> H2,
                       OptionalJacobian<9, 6> H3) const;

  /// @}

 private:
#if GTSAM_ENABLE_BOOST_SERIALIZATION
  friend class boost::serialization::access;
  template <class ARCHIVE>
  void serialize(ARCHIVE& ar, const unsigned int /*version*/) {
    ar& BOOST_SERIALIZATION_NVP(p_);
    ar& BOOST_SERIALIZATION_NVP(biasHat_);
    ar& BOOST_SERIALIZATION_NVP(deltaTij_);
  }
#endif

};

}  // namespace gtsam
