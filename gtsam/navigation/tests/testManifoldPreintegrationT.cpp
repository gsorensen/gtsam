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
#include <gtsam/navigation/ImuFactor.h>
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
// Rotating navigation frame (omegaCoriolis set): predict() Jacobians, and
// agreement with the stock NavState rotating prediction. GtsamStandard
// increments make the two preintegrators give the same PIM.
namespace {
std::shared_ptr<PreintegrationParams> rotatingParams() {
  auto p = std::make_shared<PreintegrationParams>(*testing::Params());
  p->omegaCoriolis = Vector3(0.02, -0.05, 0.1);
  return p;
}
const NavState kRotX1(Rot3::Ypr(0.2, -0.1, 0.3), Point3(30.0, -20.0, 10.0),
                      Velocity3(3.0, -1.0, 0.5));
}  // namespace

TEST(ManifoldPreintegrationT, RotatingPredictJacobians) {
  ManifoldPreintegrationT<GMBias> pim(rotatingParams(), kGMBiasHat);
  testing::integrateMeasurements(testing::SomeMeasurements(), &pim);
  const GMBias bias(Vector3(0.02, -0.01, 0.0), Vector3(0.001, -0.002, 0.004),
                    0.5, 0.7);

  Matrix9 aH1;
  Matrix96 aH2;
  pim.predict(kRotX1, bias, aH1, aH2);
  std::function<NavState(const NavState&, const GMBias&)> f =
      [&pim](const NavState& x, const GMBias& b) {
        return pim.predict(x, b, {}, {});
      };
  EXPECT(assert_equal(numericalDerivative21(f, kRotX1, bias), aH1, 1e-5));
  EXPECT(assert_equal(numericalDerivative22(f, kRotX1, bias), aH2, 1e-5));
}

// The two preintegrators give PIMs that differ by ~1e-8, so feed the stock
// PIM vector into predictRotating() to compare the prediction alone.
TEST(ManifoldPreintegrationT, RotatingMatchesNavState) {
  using CB = imuBias::ConstantBias;
  const auto p = rotatingParams();
  ManifoldPreintegrationT<CB> pim(p);
  PreintegratedImuMeasurements pimNav(p);
  testing::integrateMeasurements(testing::SomeMeasurements(), &pim);
  testing::integrateMeasurements(testing::SomeMeasurements(), &pimNav);
  EXPECT_DOUBLES_EQUAL(pimNav.deltaTij(), pim.deltaTij(), 1e-12);

  const CB bias(Vector3(0.01, -0.02, 0.005), Vector3(-0.001, 0.002, 0.003));
  Matrix96 D_pim_bias;
  const Vector9 pimVector = pimNav.biasCorrectedDelta(bias, D_pim_bias);
  Matrix9 aH1, aH2, eH1;
  Matrix96 eH2;
  const NavState actual =
      pim.predictRotating(kRotX1, pimVector, *p->omegaCoriolis, aH1, aH2);
  const NavState expected = pimNav.predict(kRotX1, bias, eH1, eH2);
  EXPECT(assert_equal(expected, actual, 1e-9));
  EXPECT(assert_equal(eH1, aH1, 1e-9));
  EXPECT(assert_equal(eH2, Matrix96(aH2 * D_pim_bias), 1e-9));
}

/* ************************************************************************* */
// Gravity along the nominal path (legacy path), as in
// testManifoldPreintegrationSE23: constant gravity gives the closed form, and
// a 600 s ECEF flight matches the truth from one-step PIMs.
namespace {
const Vector3 kOmegaIE(0, 0, 7.292115e-5);
Vector3 pointMassGravity(const Point3& r) {
  return -3.986004418e14 / std::pow(r.norm(), 3) * r;
}
Matrix3 pointMassGradient(const Point3& r) {
  const Vector3 u = r.normalized();
  return -3.986004418e14 / std::pow(r.norm(), 3) *
         (I_3x3 - 3.0 * u * u.transpose());
}
std::shared_ptr<PreintegrationParams> ecefParams(const Vector3& g) {
  auto p = std::make_shared<PreintegrationParams>(*testing::Params());
  p->omegaCoriolis = kOmegaIE;
  p->n_gravity = g;
  return p;
}
}  // namespace

TEST(ManifoldPreintegrationT, AlongPathConstantGravity) {
  using CB = imuBias::ConstantBias;
  const Vector3 g(0.3, -0.2, -9.8);
  ManifoldPreintegrationT<CB> pimClosed(ecefParams(g)), pimPath(ecefParams(g));
  const NavState x1(Rot3::Ypr(0.2, -0.1, 0.3), Point3(3.0e6, 1.0e6, 5.4e6),
                    Velocity3(3.0, -1.0, 0.5));
  pimPath.setGravityAlongPath(x1, [&g](const Point3&) { return g; });
  testing::integrateMeasurements(testing::SomeMeasurements(), &pimClosed);
  testing::integrateMeasurements(testing::SomeMeasurements(), &pimPath);
  EXPECT(assert_equal(pimClosed.predict(x1, CB()), pimPath.predict(x1, CB()),
                      1e-9));
}

TEST(ManifoldPreintegrationT, AlongPathMovingEcef) {
  using CB = imuBias::ConstantBias;
  const Point3 r0(3.0e6, 1.0e6, 5.4e6);
  const Rot3 R0 = Rot3::Ypr(0.3, 0.2, -0.1);
  const Vector3 v0 = 75.0 * kOmegaIE.cross(r0).normalized();  // eastward
  const Vector3 f = R0.unrotate(-pointMassGravity(r0));
  const Vector3 w = R0.unrotate(kOmegaIE) + Vector3(0, 0, 0.002);
  const double dt = 0.01;
  const int N = 60000;  // 600 s
  const NavState x0(R0, r0, v0);

  NavState truth = x0;
  for (int k = 0; k < N; ++k) {
    ManifoldPreintegrationT<CB> step(ecefParams(pointMassGravity(truth.position())));
    step.integrateMeasurement(f, w, dt);
    truth = step.predict(truth, CB());
  }

  ManifoldPreintegrationT<CB> pimPath(ecefParams(pointMassGravity(r0)));
  ManifoldPreintegrationT<CB> pimStart(ecefParams(pointMassGravity(r0)));
  pimPath.setGravityAlongPath(x0, pointMassGravity);
  for (int k = 0; k < N; ++k) {
    pimPath.integrateMeasurement(f, w, dt);
    pimStart.integrateMeasurement(f, w, dt);
  }
  const NavState path = pimPath.predict(x0, CB());
  const NavState start = pimStart.predict(x0, CB());
  EXPECT(assert_equal(truth.position(), path.position(), 1e-3));
  EXPECT(assert_equal(truth.velocity(), path.velocity(), 1e-5));
  EXPECT((truth.position() - start.position()).norm() > 100.0);
}

/* ************************************************************************* */
// Coupled gravity along the nominal path (legacy path), as in
// testManifoldPreintegrationSE23: Jacobians, and a 600 s ECEF flight from an
// offset nominal start.
TEST(ManifoldPreintegrationT, AlongPathCoupledJacobians) {
  const Point3 r0(3.0e6, 1.0e6, 5.4e6);
  const NavState xNom(Rot3::Ypr(0.3, 0.2, -0.1), r0,
                      75.0 * kOmegaIE.cross(r0).normalized());
  ManifoldPreintegrationT<GMBias> pim(ecefParams(pointMassGravity(r0)),
                                      kGMBiasHat);
  pim.setGravityAlongPath(xNom, pointMassGravity, pointMassGradient);
  const Vector3 f = xNom.attitude().unrotate(-pointMassGravity(r0));
  for (int k = 0; k < 2000; ++k)
    pim.integrateMeasurement(f, Vector3(0.001, -0.002, 0.003), 0.01);

  Vector9 offset;
  offset << 0.001, -0.002, 0.001, 300.0, -200.0, 100.0, 0.5, -0.3, 0.2;
  const NavState x1 = xNom.retract(offset);
  const GMBias bias(Vector3(0.02, -0.01, 0.0), Vector3(0.001, -0.002, 0.004),
                    0.5, 0.7);
  Matrix9 aH1;
  Matrix96 aH2;
  pim.predict(x1, bias, aH1, aH2);
  std::function<NavState(const NavState&, const GMBias&)> fp =
      [&pim](const NavState& x, const GMBias& b) {
        return pim.predict(x, b, {}, {});
      };
  // ECEF positions (~6e6 m): a step of 1e-5 gives ~1e-4 rounding noise in
  // the finite differences, so use 1e-3 and compare relative to the norm.
  const Matrix nH1 = numericalDerivative21(fp, x1, bias, 1e-3);
  const Matrix nH2 = numericalDerivative22(fp, x1, bias, 1e-3);
  EXPECT((nH1 - aH1).norm() < 1e-6 * aH1.norm());
  EXPECT((nH2 - aH2).norm() < 1e-6 * aH2.norm());
}

TEST(ManifoldPreintegrationT, AlongPathCoupledOffsetStart) {
  using CB = imuBias::ConstantBias;
  const Point3 r0(3.0e6, 1.0e6, 5.4e6);
  const Rot3 R0 = Rot3::Ypr(0.3, 0.2, -0.1);
  const NavState x0(R0, r0, 75.0 * kOmegaIE.cross(r0).normalized());
  const Vector3 f = R0.unrotate(-pointMassGravity(r0));
  const Vector3 w = R0.unrotate(kOmegaIE) + Vector3(0, 0, 0.002);
  const double dt = 0.01;
  const int N = 60000;  // 600 s

  NavState truth = x0;
  for (int k = 0; k < N; ++k) {
    ManifoldPreintegrationT<CB> step(ecefParams(pointMassGravity(truth.position())));
    step.integrateMeasurement(f, w, dt);
    truth = step.predict(truth, CB());
  }

  Vector9 offset;
  offset << 0.001, 0.0, 0.0, 500.0, 0.0, 0.0, 0.5, 0.0, 0.0;
  const NavState xNom = x0.retract(offset);
  ManifoldPreintegrationT<CB> coupled(ecefParams(pointMassGravity(r0)));
  ManifoldPreintegrationT<CB> uncoupled(ecefParams(pointMassGravity(r0)));
  coupled.setGravityAlongPath(xNom, pointMassGravity, pointMassGradient);
  uncoupled.setGravityAlongPath(xNom, pointMassGravity);
  for (int k = 0; k < N; ++k) {
    coupled.integrateMeasurement(f, w, dt);
    uncoupled.integrateMeasurement(f, w, dt);
  }
  const double eC =
      (coupled.predict(x0, CB()).position() - truth.position()).norm();
  const double eU =
      (uncoupled.predict(x0, CB()).position() - truth.position()).norm();
  EXPECT(eC < 0.01 * eU);
}

/* ************************************************************************* */
int main() {
  TestResult tr;
  return TestRegistry::runAllTests(tr);
}
/* ************************************************************************* */
