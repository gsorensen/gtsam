/* ----------------------------------------------------------------------------
 * GTSAM Copyright 2010, Georgia Tech Research Corporation,
 * Atlanta, Georgia 30332-0415
 * All Rights Reserved
 * See LICENSE for the license information
 * -------------------------------------------------------------------------- */

/**
 * @file    testManifoldPreintegrationT.cpp
 * @brief   Unit tests for the bias-templated SE3/NavState preintegrator
 *          ManifoldPreintegrationT with GaussMarkovBias in-window decay.
 */

#include <gtsam/base/numericalDerivative.h>
#include <gtsam/navigation/ManifoldPreintegrationT.h>

#include <CppUnitLite/TestHarness.h>

#include "imuFactorTesting.h"

/* ************************************************************************* */
// GaussMarkovBias: the analytic bias Jacobian must match re-integration for
// both in-window decay settings (on: step k debiased with exp(-t_k/tau) * b_i;
// off: frozen b_i) and both legacy increments. tau is short vs the ~1 s window
// so the decay matters.
namespace {
using GMBias = imuBias::GaussMarkovBias;
using PIM = ManifoldPreintegrationT<GMBias>;
const GMBias kGMBiasHat(Vector3(0.01, -0.02, 0.005),
                        Vector3(-0.003, 0.004, 0.002), 0.5, 0.7);

PIM gmPim(const GMBias& b, bool decay, PIM::LegacyIncrement inc) {
  PIM pim(testing::Params(), b);
  pim.setLegacyIncrement(inc);
  pim.setGMInWindowDecay(decay);
  testing::integrateMeasurements(testing::SomeMeasurements(), &pim);
  return pim;
}

std::pair<Matrix, Matrix> gmBiasJacobianNumericVsAnalytic(
    bool decay, PIM::LegacyIncrement inc) {
  Matrix96 H;
  gmPim(kGMBiasHat, decay, inc).biasCorrectedDelta(kGMBiasHat, H);
  // biasCorrectedDelta uses the [Log(R), p, v] chart (upstream convention).
  std::function<Vector9(const GMBias&)> f = [&](const GMBias& b) {
    const PIM pim = gmPim(b, decay, inc);
    Vector9 xi;
    NavState::dR(xi) = Rot3::Logmap(pim.deltaRij());
    NavState::dP(xi) = pim.deltaPij();
    NavState::dV(xi) = pim.deltaVij();
    return xi;
  };
  return {numericalDerivative11<Vector9, GMBias>(f, kGMBiasHat), Matrix(H)};
}
}  // namespace

TEST(ManifoldPreintegrationT, GMBiasJacobian_Decay_Full) {
  auto r = gmBiasJacobianNumericVsAnalytic(
      true, PIM::LegacyIncrement::ConstantBodyImu);
  EXPECT(assert_equal(r.first, r.second, 1e-5));
}

TEST(ManifoldPreintegrationT, GMBiasJacobian_Frozen_Full) {
  auto r = gmBiasJacobianNumericVsAnalytic(
      false, PIM::LegacyIncrement::ConstantBodyImu);
  EXPECT(assert_equal(r.first, r.second, 1e-5));
}

TEST(ManifoldPreintegrationT, GMBiasJacobian_Decay_Gtsam) {
  auto r = gmBiasJacobianNumericVsAnalytic(
      true, PIM::LegacyIncrement::GtsamStandard);
  EXPECT(assert_equal(r.first, r.second, 1e-5));
}

TEST(ManifoldPreintegrationT, GMBiasJacobian_Frozen_Gtsam) {
  auto r = gmBiasJacobianNumericVsAnalytic(
      false, PIM::LegacyIncrement::GtsamStandard);
  EXPECT(assert_equal(r.first, r.second, 1e-5));
}

/* ************************************************************************* */
// ConstantBodyImu finite-difference Jacobians over a long window. The delta
// position grows to ~1e6 m (specific force incl. gravity, 600 s); taking the
// differences about the large delta lost precision and inflated the vertical
// position covariance, mainly through the attitude-to-position elements of A
// (so gyro noise is needed to see it). The covariance propagated with A, B, C
// of both legacy increments must agree (they differ only in the O(dt^2) mean
// model).
TEST(ManifoldPreintegrationT, LongWindowCovarianceFullMatchesGtsam) {
  const double dt = 0.01, sigma_a = 3e-4, sigma_g = 1.5e-6;
  const Vector3 acc(0.1, 0.05, -9.81), omega(0.001, -0.002, 0.01);
  Matrix3 P_pos[2];
  const PIM::LegacyIncrement incs[2] = {PIM::LegacyIncrement::ConstantBodyImu,
                                        PIM::LegacyIncrement::GtsamStandard};
  for (int m = 0; m < 2; ++m) {
    PIM pim(testing::Params(), GMBias());
    pim.setLegacyIncrement(incs[m]);
    Matrix9 P = Matrix9::Zero(), A;
    Matrix93 B, C;
    for (int k = 0; k < 60000; ++k) {
      pim.update(acc, omega, dt, &A, &B, &C);
      P = A * P * A.transpose() +
          B * (sigma_a * sigma_a / dt) * B.transpose() +
          C * (sigma_g * sigma_g / dt) * C.transpose();
    }
    P_pos[m] = P.block<3, 3>(3, 3);
  }
  for (int i = 0; i < 3; ++i)
    EXPECT_DOUBLES_EQUAL(P_pos[1](i, i), P_pos[0](i, i), 0.02 * P_pos[1](i, i));
}

/* ************************************************************************* */
int main() {
  TestResult tr;
  return TestRegistry::runAllTests(tr);
}
/* ************************************************************************* */
