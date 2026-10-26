/* ----------------------------------------------------------------------------

 * GTSAM Copyright 2010, Georgia Tech Research Corporation,
 * Atlanta, Georgia 30332-0415
 * All Rights Reserved
 * Authors: Frank Dellaert, et al. (see THANKS for the full author list)

 * See LICENSE for the license information

 * -------------------------------------------------------------------------- */

/**
 *  @file  PreintegrationBaseT.h
 *  @author Luca Carlone
 *  @author Stephen Williams
 *  @author Richard Roberts
 *  @author Vadim Indelman
 *  @author David Jensen
 *  @author Frank Dellaert
 **/

#pragma once

#include <gtsam/linear/NoiseModel.h>
#include <gtsam/navigation/ImuBias.h>
#include <gtsam/navigation/NavState.h>
#include <gtsam/navigation/PreintegrationParams.h>

#include <functional>
#include <iosfwd>
#include <optional>
#include <ostream>
#include <string>
#include <utility>

namespace gtsam {

// Forward declarations for operator<< template
template <typename Bias>
class PreintegrationBaseT;

template <typename Bias>
std::ostream& operator<<(std::ostream& os, const PreintegrationBaseT<Bias>& pim);

/**
 * PreintegrationBaseT is the base class for PreintegratedMeasurements
 * (in ImuFactor) and CombinedPreintegratedMeasurements (in CombinedImuFactor).
 * It includes the definitions of the preintegrated variables and the methods
 * to access, print, and compare them.
 */
template <typename Bias = imuBias::ConstantBias>
class GTSAM_EXPORT PreintegrationBaseT {
 public:
  typedef PreintegrationParams Params;

  PreintegrationBaseT(const std::shared_ptr<Params>& p, const Bias& biasHat)
      : p_(p), biasHat_(biasHat), deltaTij_(0.0) {}

 protected:
  std::shared_ptr<Params> p_;

  /// Acceleration and gyro bias used for preintegration
  Bias biasHat_;

  /// Time interval from i to j
  double deltaTij_;

  /// Gravity along the nominal path (see setGravityAlongPath()). Not
  /// serialized.
  std::optional<NavState> nominalStart_;  ///< nominal state at time i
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

  /// Default constructor for serialization
  PreintegrationBaseT() {}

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

  /// Virtual destructor for serialization
  virtual ~PreintegrationBaseT() {}

 public:
  /// @name Constructors
  /// @{

  /// @}

  /// @name Basic utilities
  /// @{
  /// Re-initialize PreintegratedMeasurements
  virtual void resetIntegration() = 0;

  /// @name Basic utilities
  /// @{
  /// Re-initialize PreintegratedMeasurements and set new bias
  void resetIntegrationAndSetBias(const Bias& biasHat);

  /// check parameters equality: checks whether shared pointer points to same
  /// Params object.
  bool matchesParamsWith(const PreintegrationBaseT& other) const {
    return p_.get() == other.p_.get();
  }

  /// shared pointer to params
  const std::shared_ptr<Params>& params() const { return p_; }

  /// const reference to params
  Params& p() const { return *p_; }

  /// @}

  /// @name Instance variables access
  /// @{
  const Bias& biasHat() const { return biasHat_; }
  double deltaTij() const { return deltaTij_; }

  virtual Vector3 deltaPij() const = 0;
  virtual Vector3 deltaVij() const = 0;
  virtual Rot3 deltaRij() const = 0;
  virtual NavState deltaXij() const = 0;

  // Exposed for MATLAB
  Vector6 biasHatVector() const { return biasHat_.vector(); }
  /// @}

  /// @name Testable
  /// @{
  GTSAM_EXPORT friend std::ostream& operator<< <Bias>(std::ostream& os,
                                               const PreintegrationBaseT<Bias>& pim);
  virtual void print(const std::string& s = "") const;
  /// @}

  /// @name Main functionality
  /// @{

  /**
   * Subtract estimate and correct for sensor pose
   * Compute the derivatives due to non-identity body_P_sensor (rotation and
   * centrifugal acc) Ignore D_correctedOmega_measuredAcc as it is trivially
   * zero
   */
  std::pair<Vector3, Vector3> correctMeasurementsBySensorPose(
      const Vector3& unbiasedAcc, const Vector3& unbiasedOmega,
      OptionalJacobian<3, 3> correctedAcc_H_unbiasedAcc = {},
      OptionalJacobian<3, 3> correctedAcc_H_unbiasedOmega = {},
      OptionalJacobian<3, 3> correctedOmega_H_unbiasedOmega = {}) const;

  /**
   *  Update preintegrated measurements and get derivatives
   * It takes measured quantities in the j frame
   * Modifies preintegrated quantities in place after correcting for bias and
   * possibly sensor pose
   */
  virtual void update(const Vector3& measuredAcc, const Vector3& measuredOmega,
                      const double dt, Matrix9* A, Matrix93* B,
                      Matrix93* C) = 0;

  /// Version without derivatives
  virtual void integrateMeasurement(const Vector3& measuredAcc,
                                    const Vector3& measuredOmega,
                                    const double dt);

  /// Given the estimate of the bias, return a NavState tangent vector
  /// summarizing the preintegrated IMU measurements so far
  virtual Vector9 biasCorrectedDelta(const Bias& bias_i,
                                     OptionalJacobian<9, 6> H = {}) const = 0;

  /**
   * Gravity along the nominal path, for long intervals in a rotating frame
   * (e.g. ECEF). Each IMU step uses gravity(r) at the nominal position at
   * the start of the step, predicted from nominalStart with biasHat. The
   * world-frame gravity part of W is accumulated step by step, so predict()
   * keeps the form P(W * phi_dt(L(X_i)) * U), with gravity as a known time
   * signal. p().n_gravity is then not used. resetIntegration() clears this;
   * call it again after each reset.
   *
   * With a gravity gradient d(gamma)/dr, W is also coupled to the state at
   * time i to first order: W(X_i) = W + dW/dxi * xi, xi =
   * Local(nominalStart, X_i). The derivative follows the nominal path,
   * including the feedback of gravity on the path (the Schuler loop).
   */
  void setGravityAlongPath(
      const NavState& nominalStart,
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

  /// Predict state at time j. If p().omegaCoriolis is set, the navigation
  /// frame rotates at that constant rate (e.g. ECEF) and p().n_gravity must
  /// be the gravitation only.
  NavState predict(const NavState& state_i, const Bias& bias_i,
                   OptionalJacobian<9, 9> H1 = {},
                   OptionalJacobian<9, 6> H2 = {}) const;

  /// Rotating-frame part of predict(): P(W * phi_dt(L(X_i)) * U(pim)).
  /// H1 = d(X_j)/d(X_i), H2 = d(X_j)/d(pim).
  NavState predictRotating(const NavState& state_i, const Vector9& pim,
                           const Vector3& omega,
                           OptionalJacobian<9, 9> H1 = {},
                           OptionalJacobian<9, 9> H2 = {}) const;

  /// Calculate error given navStates
  Vector9 computeError(const NavState& state_i, const NavState& state_j,
                       const Bias& bias_i, OptionalJacobian<9, 9> H1,
                       OptionalJacobian<9, 9> H2,
                       OptionalJacobian<9, 6> H3) const;

  /**
   * Compute errors w.r.t. preintegrated measurements and jacobians
   * wrt pose_i, vel_i, bias_i, pose_j, bias_j
   */
  Vector9 computeErrorAndJacobians(
      const Pose3& pose_i, const Vector3& vel_i, const Pose3& pose_j,
      const Vector3& vel_j, const Bias& bias_i, OptionalJacobian<9, 6> H1 = {},
      OptionalJacobian<9, 3> H2 = {}, OptionalJacobian<9, 6> H3 = {},
      OptionalJacobian<9, 3> H4 = {}, OptionalJacobian<9, 6> H5 = {}) const;

 private:
#if GTSAM_ENABLE_BOOST_SERIALIZATION
  /** Serialization function */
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
