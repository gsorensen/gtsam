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
 *  @author Varun Agrawal
 **/

#include <gtsam/base/numericalDerivative.h>
#include <gtsam/navigation/PreintegrationBaseT.h>

#include <cassert>

#include "gtsam/navigation/ImuBias.h"

using namespace std;

namespace gtsam {

//------------------------------------------------------------------------------
// template <typename Bias>
// PreintegrationBaseT::PreintegrationBaseT(const std::shared_ptr<Params>& p,
//                                             const Bias& biasHat)
//    : p_(p), biasHat_(biasHat), deltaTij_(0.0) {}

//------------------------------------------------------------------------------
template <typename Bias>
ostream& operator<<(ostream& os, const PreintegrationBaseT<Bias>& pim) {
  os << "    deltaTij = " << pim.deltaTij_ << endl;
  os << "    deltaRij.ypr = (" << pim.deltaRij().ypr().transpose() << ")"
     << endl;
  os << "    deltaPij = " << pim.deltaPij().transpose() << endl;
  os << "    deltaVij = " << pim.deltaVij().transpose() << endl;
  os << "    gyrobias = " << pim.biasHat_.gyroscope().transpose() << endl;
  os << "    acc_bias = " << pim.biasHat_.accelerometer().transpose() << endl;
  return os;
}

//------------------------------------------------------------------------------
template <typename Bias>
void PreintegrationBaseT<Bias>::print(const string& s) const {
  cout << (s.empty() ? s : s + "\n") << *this << endl;
}

//------------------------------------------------------------------------------
template <typename Bias>
void PreintegrationBaseT<Bias>::resetIntegrationAndSetBias(const Bias& biasHat) {
  biasHat_ = biasHat;
  resetIntegration();
}

//------------------------------------------------------------------------------
template <typename Bias>
pair<Vector3, Vector3>
PreintegrationBaseT<Bias>::correctMeasurementsBySensorPose(
    const Vector3& unbiasedAcc, const Vector3& unbiasedOmega,
    OptionalJacobian<3, 3> correctedAcc_H_unbiasedAcc,
    OptionalJacobian<3, 3> correctedAcc_H_unbiasedOmega,
    OptionalJacobian<3, 3> correctedOmega_H_unbiasedOmega) const {
  assert(p().body_P_sensor);

  // Compensate for sensor-body displacement if needed: we express the
  // quantities (originally in the IMU frame) into the body frame Equations
  // below assume the "body" frame is the CG

  // Get sensor to body rotation matrix
  const Matrix3 bRs = p().body_P_sensor->rotation().matrix();

  // Convert angular velocity and acceleration from sensor to body frame
  Vector3 correctedAcc = bRs * unbiasedAcc;
  const Vector3 correctedOmega = bRs * unbiasedOmega;

  // Jacobians
  if (correctedAcc_H_unbiasedAcc) *correctedAcc_H_unbiasedAcc = bRs;
  if (correctedAcc_H_unbiasedOmega) *correctedAcc_H_unbiasedOmega = Z_3x3;
  if (correctedOmega_H_unbiasedOmega) *correctedOmega_H_unbiasedOmega = bRs;

  // Centrifugal acceleration
  const Vector3 b_arm = p().body_P_sensor->translation();
  if (!b_arm.isZero()) {
    // Subtract out the the centripetal acceleration from the unbiased one
    // to get linear acceleration vector in the body frame:
    const Matrix3 body_Omega_body = skewSymmetric(correctedOmega);
    const Vector3 b_velocity_bs =
        body_Omega_body * b_arm;  // magnitude: omega * arm
    correctedAcc -= body_Omega_body * b_velocity_bs;

    // Update derivative: centrifugal causes the correlation between acc and
    // omega!!!
    if (correctedAcc_H_unbiasedOmega) {
      double wdp = correctedOmega.dot(b_arm);
      const Matrix3 diag_wdp = Vector3::Constant(wdp).asDiagonal();
      *correctedAcc_H_unbiasedOmega =
          -(diag_wdp + correctedOmega * b_arm.transpose()) * bRs.matrix() +
          2 * b_arm * unbiasedOmega.transpose();
    }
  }

  return make_pair(correctedAcc, correctedOmega);
}

//------------------------------------------------------------------------------
template <typename Bias>
void PreintegrationBaseT<Bias>::integrateMeasurement(
    const Vector3& measuredAcc, const Vector3& measuredOmega, double dt) {
  // NOTE(frank): integrateMeasurement always needs to compute the derivatives,
  // even when not of interest to the caller. Provide scratch space here.
  Matrix9 A;
  Matrix93 B, C;
  const GravityStep gamma = nominalGravity();
  update(measuredAcc, measuredOmega, dt, &A, &B, &C);
  accumulateGravity(gamma, dt);
}

//------------------------------------------------------------------------------
template <typename Bias>
typename PreintegrationBaseT<Bias>::GravityStep
PreintegrationBaseT<Bias>::nominalGravity() const {
  GravityStep step;
  if (!nominalStart_) return step;
  // d(X_k)/d(xi) at xi = 0; its dP rows give the position change in the
  // body frame of X_k, so dr/dxi = R_k * H.middleRows<3>(3).
  Matrix9 H;
  const NavState x = predict(*nominalStart_, biasHat_,
                             gravityGradient_ ? &H : nullptr, {});
  step.gamma = gravity_(x.position());
  if (gravityGradient_) {
    const Matrix3 Gamma = gravityGradient_(x.position());
    const Matrix3 R = x.R();
    step.dGamma_dXi = Gamma * R * H.middleRows<3>(3);
    step.bodyGradient = R.transpose() * Gamma * R;
  }
  return step;
}

//------------------------------------------------------------------------------
// One step of the world-frame gravity part of W (lifted coordinates):
//   g_p <- A (g_p + dt g_v) + Gamma_p gamma dt^2
//   g_v <- A g_v + Gamma_v gamma dt
// with A = Exp(-Omega dt). For constant gamma this gives the W of
// predictRotating() over the whole interval.
//------------------------------------------------------------------------------
template <typename Bias>
void PreintegrationBaseT<Bias>::accumulateGravity(const GravityStep& step,
                                                  double dt) {
  if (!nominalStart_) return;
  const Vector3& gamma = step.gamma;
  const Vector3 omega = p().omegaCoriolis.value_or(Vector3::Zero());
  const so3::DexpFunctor earthRotation(-omega * dt);
  const Matrix3 A = earthRotation.Rodrigues().left();
  const Matrix3 gammaVelocity = earthRotation.Jacobian().left();
  const Matrix3 gammaPosition = gammaVelocity - earthRotation.Gamma().left();
  gravityP_ = A * (gravityP_ + dt * gravityV_) + gammaPosition * gamma * (dt * dt);
  gravityV_ = A * gravityV_ + gammaVelocity * gamma * dt;
  // Same recursion for the derivative with respect to xi.
  gravityPJ_ = A * (gravityPJ_ + dt * gravityVJ_) +
               gammaPosition * step.dGamma_dXi * (dt * dt);
  gravityVJ_ = A * gravityVJ_ + gammaVelocity * step.dGamma_dXi * dt;
}

//------------------------------------------------------------------------------
template <typename Bias>
NavState PreintegrationBaseT<Bias>::predict(const NavState& state_i,
                                           const Bias& bias_i,
                                           OptionalJacobian<9, 9> H1,
                                           OptionalJacobian<9, 6> H2) const {
  Matrix96 D_biasCorrected_bias;
  Vector9 biasCorrected =
      biasCorrectedDelta(bias_i, H2 ? &D_biasCorrected_bias : nullptr);

  // Rotating navigation frame (omegaCoriolis set, e.g. ECEF), or gravity
  // along the nominal path.
  const auto& omegaCoriolis = p().omegaCoriolis;
  const bool rotating = omegaCoriolis && !omegaCoriolis->isZero(0.0);
  if (rotating || gravityAlongPath()) {
    Matrix9 D_predict_biasCorrected;
    const NavState state_j = predictRotating(
        state_i, biasCorrected, omegaCoriolis.value_or(Vector3::Zero()), H1,
        H2 ? &D_predict_biasCorrected : nullptr);
    if (H2) *H2 = D_predict_biasCorrected * D_biasCorrected_bias;
    return state_j;
  }

  // Correct the preintegrated delta for the initial velocity and gravity.
  // This reproduces the (now deprecation-gated) NavState::correctPIM verbatim
  // using only public NavState API, so it is mathematically identical to the
  // upstream inertial prediction. D_delta_state = d(xi)/d(state_i); the
  // Jacobian d(xi)/d(biasCorrected) is the identity (correctPIM's H2).
  // Tangent order is NavState's [dR, dP, dV].
  const double dt = deltaTij_;
  const double dt22 = 0.5 * dt * dt;
  const Rot3 nRb = state_i.attitude();
  const Velocity3 n_v = state_i.velocity();  // derivative wrt state is Ri
  const Vector3& n_gravity = p().n_gravity;

  Vector9 xi;
  Matrix3 D_dP_Ri1, D_dP_Ri2, D_dP_nv, D_dV_Ri;
  NavState::dR(xi) = NavState::dR(biasCorrected);
  NavState::dP(xi) =
      NavState::dP(biasCorrected) +
      dt * nRb.unrotate(n_v, H1 ? &D_dP_Ri1 : nullptr, H1 ? &D_dP_nv : nullptr) +
      dt22 * nRb.unrotate(n_gravity, H1 ? &D_dP_Ri2 : nullptr);
  NavState::dV(xi) =
      NavState::dV(biasCorrected) +
      dt * nRb.unrotate(n_gravity, H1 ? &D_dV_Ri : nullptr);

  Matrix9 D_delta_state;
  if (H1) {
    D_delta_state.setZero();
    const Matrix3 Ri = nRb.matrix();
    D_delta_state.block<3, 3>(3, 0) += dt * D_dP_Ri1 + dt22 * D_dP_Ri2;  // dP/dR
    D_delta_state.block<3, 3>(3, 6) += dt * D_dP_nv * Ri;                // dP/dV
    D_delta_state.block<3, 3>(6, 0) += dt * D_dV_Ri;                     // dV/dR
  }

  // Retract back to the NavState manifold. d(xi)/d(biasCorrected) == I.
  Matrix9 D_predict_state, D_predict_delta;
  NavState state_j = state_i.retract(xi, H1 ? &D_predict_state : nullptr,
                                     H1 || H2 ? &D_predict_delta : nullptr);
  if (H1) *H1 = D_predict_state + D_predict_delta * D_delta_state;
  if (H2) *H2 = D_predict_delta * D_biasCorrected_bias;
  return state_j;
}

//------------------------------------------------------------------------------
// Prediction in a frame that rotates at the constant rate Omega (Brossard's
// rotating-Earth form). NavState's own PIMPredictionRotating is private, so
// this repeats it with the public NavState API:
//
//   X_j = P( W * phi_dt(L(X_i)) * U )
//
//   U    = (Exp(dR), dP, dV)          — the bias-corrected PIM
//   L(X) = (R, p, v + Omega x p)      — lift to transported velocity
//   P(Y) = (R, p, v - Omega x p)      — project back to frame velocity
//   W    = (A, Gamma_p g dt^2, Gamma_v g dt),  A = Exp(-Omega dt).
// Tangent order is NavState's [dR, dP, dV]. n_gravity must be the
// gravitation only; L and P give the centrifugal term.
//------------------------------------------------------------------------------
template <typename Bias>
NavState PreintegrationBaseT<Bias>::predictRotating(
    const NavState& state_i, const Vector9& pim, const Vector3& omega,
    OptionalJacobian<9, 9> H1, OptionalJacobian<9, 9> H2) const {
  const double dt = deltaTij_;
  const Matrix3 omegaCross = skewSymmetric(omega);

  // U and its Jacobian with respect to the PIM vector.
  Matrix3 D_deltaR_dR;
  const Rot3 deltaR =
      Rot3::Expmap(NavState::dR(pim), H2 ? &D_deltaR_dR : nullptr);
  const NavState U(deltaR, Point3(NavState::dP(pim)),
                   Velocity3(NavState::dV(pim)));

  // W: Earth rotation over dt plus gravity (constant n_gravity, or the
  // gravity accumulated along the nominal path).
  const so3::DexpFunctor earthRotation(-omega * dt);
  const Rot3 A(earthRotation.Rodrigues().left());
  Vector3 W_p = gravityP_, W_v = gravityV_;
  if (!gravityAlongPath()) {
    const Matrix3 gammaVelocity = earthRotation.Jacobian().left();
    const Matrix3 gammaPosition = gammaVelocity - earthRotation.Gamma().left();
    const Vector3& g = p().n_gravity;
    W_p = gammaPosition * g * (dt * dt);
    W_v = gammaVelocity * g * dt;
  }
  // First-order coupling to X_i: W += dW/dxi * xi, xi = Local(X_nom, X_i).
  // Body perturbation of W: dP = A^T dW_p, dV = A^T dW_v.
  const bool coupled = gravityAlongPath() && gravityGradient_;
  Matrix9 D_W_X;
  if (coupled) {
    Matrix9 D_xi_X;
    const Vector9 xi =
        nominalStart_->localCoordinates(state_i, {}, H1 ? &D_xi_X : nullptr);
    W_p += gravityPJ_ * xi;
    W_v += gravityVJ_ * xi;
    if (H1) {
      Matrix9 D_W_xi = Matrix9::Zero();
      D_W_xi.block<3, 9>(3, 0) = A.transpose() * gravityPJ_;
      D_W_xi.block<3, 9>(6, 0) = A.transpose() * gravityVJ_;
      D_W_X = D_W_xi * D_xi_X;
    }
  }
  const NavState W(A, Point3(W_p), Velocity3(W_v));

  // L(X_i). Body perturbation: dV_L = dV + R^T [Omega]x R dP.
  const Matrix3 Ri = state_i.R();
  const NavState L(state_i.attitude(), state_i.position(),
                   Velocity3(state_i.velocity() +
                             omegaCross * state_i.position()));
  Matrix9 D_L_X = I_9x9;
  D_L_X.block<3, 3>(6, 3) = Ri.transpose() * omegaCross * Ri;

  // phi_dt(L) = (R, p + dt v, v). Body perturbation: dP += dt dV.
  const NavState Phi(L.attitude(), Point3(L.position() + dt * L.velocity()),
                     L.velocity());
  Matrix9 D_Phi_L = I_9x9;
  D_Phi_L.block<3, 3>(3, 6) = dt * I_3x3;

  // Y = W * (Phi * U).
  Matrix9 D_PhiU_Phi, D_PhiU_U, D_Y_W, D_Y_PhiU;
  const NavState PhiU = Phi.compose(U, H1 ? &D_PhiU_Phi : nullptr,
                                    H2 ? &D_PhiU_U : nullptr);
  const NavState Y = W.compose(PhiU, (coupled && H1) ? &D_Y_W : nullptr,
                               (H1 || H2) ? &D_Y_PhiU : nullptr);

  // P(Y). Body perturbation: dV_P = dV - R^T [Omega]x R dP.
  const Matrix3 Rj = Y.R();
  Matrix9 D_P_Y = I_9x9;
  D_P_Y.block<3, 3>(6, 3) = -Rj.transpose() * omegaCross * Rj;

  if (H1) {
    *H1 = D_P_Y * D_Y_PhiU * D_PhiU_Phi * D_Phi_L * D_L_X;
    if (coupled) *H1 += D_P_Y * D_Y_W * D_W_X;
  }
  if (H2) {
    const Matrix3 deltaRt = deltaR.transpose();
    Matrix9 D_U_pim = Matrix9::Zero();
    D_U_pim.block<3, 3>(0, 0) = D_deltaR_dR;
    D_U_pim.block<3, 3>(3, 3) = deltaRt;
    D_U_pim.block<3, 3>(6, 6) = deltaRt;
    *H2 = D_P_Y * D_Y_PhiU * D_PhiU_U * D_U_pim;
  }
  return NavState(Y.attitude(), Y.position(),
                  Velocity3(Y.velocity() - omegaCross * Y.position()));
}

//------------------------------------------------------------------------------
template <typename Bias>
Vector9 PreintegrationBaseT<Bias>::computeError(
    const NavState& state_i, const NavState& state_j, const Bias& bias_i,
    OptionalJacobian<9, 9> H1, OptionalJacobian<9, 9> H2,
    OptionalJacobian<9, 6> H3) const {
  // Predict state at time j
  Matrix9 D_predict_state_i;
  Matrix96 D_predict_bias_i;
  NavState predictedState_j = predict(
      state_i, bias_i, H1 ? &D_predict_state_i : 0, H3 ? &D_predict_bias_i : 0);

  // Calculate error
  Matrix9 D_error_state_j, D_error_predict;
  Vector9 error =
      state_j.localCoordinates(predictedState_j, H2 ? &D_error_state_j : 0,
                               H1 || H3 ? &D_error_predict : 0);

  if (H1) *H1 << D_error_predict * D_predict_state_i;
  if (H2) *H2 << D_error_state_j;
  if (H3) *H3 << D_error_predict * D_predict_bias_i;

  return error;
}

//------------------------------------------------------------------------------
template <typename Bias>
Vector9 PreintegrationBaseT<Bias>::computeErrorAndJacobians(
    const Pose3& pose_i, const Vector3& vel_i, const Pose3& pose_j,
    const Vector3& vel_j, const Bias& bias_i, OptionalJacobian<9, 6> H1,
    OptionalJacobian<9, 3> H2, OptionalJacobian<9, 6> H3,
    OptionalJacobian<9, 3> H4, OptionalJacobian<9, 6> H5) const {
  // Note that derivative of constructors below is not identity for velocity,
  // but a 9*3 matrix == Z_3x3, Z_3x3, state.R().transpose()
  NavState state_i(pose_i, vel_i);
  NavState state_j(pose_j, vel_j);

  // Predict state at time j
  Matrix9 D_error_state_i, D_error_state_j;
  Vector9 error =
      computeError(state_i, state_j, bias_i, H1 || H2 ? &D_error_state_i : 0,
                   H3 || H4 ? &D_error_state_j : 0, H5);

  // Separate out derivatives in terms of 5 arguments
  // Note that doing so requires special treatment of velocities, as when
  // treated as separate variables the retract applied will not be the
  // semi-direct product in NavState Instead, the velocities in nav are updated
  // using a straight addition This is difference is accounted for by the
  // R().transpose calls below
  if (H1) *H1 << D_error_state_i.leftCols<6>();
  if (H2) *H2 << D_error_state_i.rightCols<3>() * state_i.R().transpose();
  if (H3) *H3 << D_error_state_j.leftCols<6>();
  if (H4) *H4 << D_error_state_j.rightCols<3>() * state_j.R().transpose();

  return error;
}

//------------------------------------------------------------------------------

}  // namespace gtsam

// Explicit instantiation
template class gtsam::PreintegrationBaseT<gtsam::imuBias::ConstantBias>;
template class gtsam::PreintegrationBaseT<gtsam::imuBias::GaussMarkovBias>;
template std::ostream& gtsam::operator<< <gtsam::imuBias::ConstantBias>(
    std::ostream& os,
    const gtsam::PreintegrationBaseT<gtsam::imuBias::ConstantBias>& pim);
template std::ostream& gtsam::operator<< <gtsam::imuBias::GaussMarkovBias>(
    std::ostream& os,
    const gtsam::PreintegrationBaseT<gtsam::imuBias::GaussMarkovBias>& pim);
