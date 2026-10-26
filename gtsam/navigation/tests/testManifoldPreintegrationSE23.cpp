/* ----------------------------------------------------------------------------
 * GTSAM Copyright 2010, Georgia Tech Research Corporation,
 * Atlanta, Georgia 30332-0415
 * All Rights Reserved
 * See LICENSE for the license information
 * -------------------------------------------------------------------------- */

/**
 * @file    testManifoldPreintegrationSE23.cpp
 * @brief   Unit tests for ManifoldPreintegrationSE23 (Barrau SE_2(3) form).
 */

#include <gtsam/base/numericalDerivative.h>
#include <gtsam/navigation/ImuFactor.h>
#include <gtsam/navigation/ManifoldPreintegrationSE23.h>

#include <CppUnitLite/TestHarness.h>

#include "imuFactorTesting.h"

using namespace std::placeholders;

/* ************************************************************************* */
// The class's bias-Jacobian blocks live in the SE_2(3) tangent of the
// *biasCorrectedDelta*, not on the (R, v, p) fields of deltaXij_. Verify by
// comparing H = d(biasCorrectedDelta)/d(bias_i) against a numerical derivative
// around a small nonzero biasHat (so the linearization matches a finite-
// difference probe).
TEST(ManifoldPreintegrationSE23, BiasCorrectedDeltaJacobian) {
  testing::SomeMeasurements measurements;

  const Bias biasHat(Vector3(0.01, -0.02, 0.005),
                     Vector3(-0.003, 0.004, 0.002));
  ManifoldPreintegrationSE23<> pim(testing::Params(), biasHat);
  testing::integrateMeasurements(measurements, &pim);

  std::function<Vector9(const Bias&)> f = [&](const Bias& b) {
    return pim.biasCorrectedDelta(b, {});
  };

  Matrix96 aH;
  pim.biasCorrectedDelta(biasHat, aH);

  EXPECT(assert_equal(numericalDerivative11<Vector9, Bias>(f, biasHat),
                      Matrix(aH), 1e-6));
}

/* ************************************************************************* */
// Check predict() Jacobians with numerical derivatives.
TEST(ManifoldPreintegrationSE23, PredictJacobians) {
  testing::SomeMeasurements measurements;
  ManifoldPreintegrationSE23<> pim(testing::Params());
  testing::integrateMeasurements(measurements, &pim);

  const Se23 x1(Rot3::Yaw(0.2), Vector3(0.4, -0.1, 0.05),
                         Point3(0.3, -0.2, 0.1));
  const Bias bias(Vector3(0.01, -0.02, 0.005), Vector3(-0.001, 0.002, 0.003));

  Matrix9 aH1;
  Matrix96 aH2;
  pim.predict(x1, bias, aH1, aH2);

  std::function<Se23(const Se23&, const Bias&)> f =
      [&](const Se23& s, const Bias& b) {
        return pim.predict(s, b);
      };

  EXPECT(assert_equal(numericalDerivative21(f, x1, bias), aH1, 1e-5));
  EXPECT(assert_equal(numericalDerivative22(f, x1, bias), aH2, 1e-5));
}

/* ************************************************************************* */
// Check computeError() Jacobians with numerical derivatives.
TEST(ManifoldPreintegrationSE23, ComputeErrorJacobians) {
  testing::SomeMeasurements measurements;
  ManifoldPreintegrationSE23<> pim(testing::Params());
  testing::integrateMeasurements(measurements, &pim);

  const Se23 x1(Rot3::Yaw(0.2), Vector3(0.4, -0.1, 0.05),
                         Point3(0.3, -0.2, 0.1));
  const Se23 x2 = pim.predict(x1, Bias());
  const Bias bias(Vector3(0.01, -0.02, 0.005), Vector3(-0.001, 0.002, 0.003));

  Matrix9 aH1, aH2;
  Matrix96 aH3;
  pim.computeError(x1, x2, bias, aH1, aH2, aH3);

  std::function<Vector9(const Se23&, const Se23&,
                        const Bias&)>
      f = [&](const Se23& a, const Se23& b, const Bias& c) {
        return pim.computeError(a, b, c, nullptr, nullptr, nullptr);
      };

  EXPECT(assert_equal(numericalDerivative31(f, x1, x2, bias), aH1, 1e-5));
  EXPECT(assert_equal(numericalDerivative32(f, x1, x2, bias), aH2, 1e-5));
  EXPECT(assert_equal(numericalDerivative33(f, x1, x2, bias), aH3, 1e-5));
}

/* ************************************************************************* */
// Sanity: zero gyro, constant acc along +x with zero gravity should give a
// kinematic straight-line trajectory.
TEST(ManifoldPreintegrationSE23, StraightLineZeroGravity) {
  auto p = std::make_shared<PreintegrationParams>(Vector3::Zero());
  p->gyroscopeCovariance = 1e-8 * I_3x3;
  p->accelerometerCovariance = 1e-8 * I_3x3;
  p->integrationCovariance = 1e-8 * I_3x3;

  ManifoldPreintegrationSE23<> pim(p);
  const Vector3 acc(1.0, 0.0, 0.0);
  const Vector3 omega = Vector3::Zero();
  const double dt = 0.01;
  const int N = 100;
  for (int i = 0; i < N; ++i) pim.integrateMeasurement(acc, omega, dt);

  const double T = N * dt;  // 1.0 s
  const Se23 x1;   // identity
  const Se23 x2 = pim.predict(x1, Bias());

  EXPECT(assert_equal(Rot3(), x2.rotation(), 1e-9));
  // v = a * T = 1.0
  EXPECT(assert_equal(Vector3(1.0, 0, 0), x2.x(0), 1e-6));
  // p = 0.5 * a * T^2 = 0.5
  EXPECT(assert_equal(Point3(0.5, 0, 0), x2.x(1), 1e-6));
  EXPECT_DOUBLES_EQUAL(T, pim.deltaTij(), 1e-9);
}

/* ************************************************************************* */
// Sanity: zero bias -> computeError on predicted state is zero.
TEST(ManifoldPreintegrationSE23, ZeroResidualAtPrediction) {
  testing::SomeMeasurements measurements;
  ManifoldPreintegrationSE23<> pim(testing::Params());
  testing::integrateMeasurements(measurements, &pim);

  const Se23 x1(Rot3::Ypr(0.1, -0.2, 0.3), Vector3(0.5, 0.1, -0.2),
                         Point3(1.0, 2.0, -0.5));
  const Bias bias;
  const Se23 x2 = pim.predict(x1, bias);

  const Vector9 e =
      pim.computeError(x1, x2, bias, nullptr, nullptr, nullptr);
  EXPECT(assert_equal(Vector(Vector9::Zero()), Vector(e), 1e-8));
}

/* ************************************************************************* */
// Phase-A check: the one-step 9x9 transition A must be Ad(Yhat^{-1})*F_dt, whose
// top-left 3x3 block is Exp(-w_hat*dt) (ref assertion #4). Under the old
// A = F_dt (identity top-left) this fails.
TEST(ManifoldPreintegrationSE23, TransitionTopLeftIsExpNegOmega) {
  ManifoldPreintegrationSE23<> pim(testing::Params());  // zero biasHat
  const Vector3 acc(0.05, 0.09, 0.01), omega(0.03, 0.09, 0.06);
  const double dt = 0.01;
  Matrix9 A;
  Matrix93 B, C;
  pim.update(acc, omega, dt, &A, &B, &C);
  EXPECT(assert_equal(Rot3::Expmap(-omega * dt).matrix(),
                      Matrix3(A.block<3, 3>(0, 0)), 1e-12));
}

/* ************************************************************************* */
// Strong bias-Jacobian check: the accumulated J_bias must equal the first-order
// sensitivity of the *re-integrated* preintegrated delta to the linearization
// bias (ref assertion #9). This exercises the full transition A across the
// whole window; it fails under A = F_dt (missing the rotational coupling).
namespace {
Vector9 reintegratedLog(const testing::SomeMeasurements& ms, const Bias& b,
                        SE23IncrementModel model) {
  ManifoldPreintegrationSE23<> pim(testing::Params(), b, model);
  testing::integrateMeasurements(ms, &pim);
  return Se23::Logmap(pim.deltaXij());
}

// Returns {numeric FD, analytic J_bias} for comparison inside a TEST.
std::pair<Matrix, Matrix> biasJacobianNumericVsAnalytic(
    SE23IncrementModel model) {
  testing::SomeMeasurements ms;
  const Bias biasHat(Vector3(0.01, -0.02, 0.005),
                     Vector3(-0.003, 0.004, 0.002));
  ManifoldPreintegrationSE23<> pim(testing::Params(), biasHat, model);
  testing::integrateMeasurements(ms, &pim);

  Matrix96 H;
  pim.biasCorrectedDelta(biasHat, H);

  std::function<Vector9(const Bias&)> f = [&](const Bias& b) {
    return reintegratedLog(ms, b, model);
  };
  return {numericalDerivative11<Vector9, Bias>(f, biasHat), Matrix(H)};
}
}  // namespace

TEST(ManifoldPreintegrationSE23, BiasJacobianVsReintegration_Simple) {
  auto r = biasJacobianNumericVsAnalytic(SE23IncrementModel::SimpleGlobalAcc);
  EXPECT(assert_equal(r.first, r.second, 1e-5));
}

TEST(ManifoldPreintegrationSE23, BiasJacobianVsReintegration_Full) {
  auto r = biasJacobianNumericVsAnalytic(SE23IncrementModel::ConstantBodyImu);
  EXPECT(assert_equal(r.first, r.second, 1e-5));
}

/* ************************************************************************* */
// GaussMarkovBias: the analytic bias Jacobian must match re-integration for
// both in-window decay settings (on: step k debiased with exp(-t_k/tau) * b_i;
// off: frozen b_i). tau is short vs the ~1 s window so the decay matters.
namespace {
using GMBias = imuBias::GaussMarkovBias;
const GMBias kGMBiasHat(Vector3(0.01, -0.02, 0.005),
                        Vector3(-0.003, 0.004, 0.002), 0.5, 0.7);

ManifoldPreintegrationSE23<GMBias> gmPim(const GMBias& b, bool decay) {
  ManifoldPreintegrationSE23<GMBias> pim(testing::Params(), b,
                                         SE23IncrementModel::ConstantBodyImu);
  pim.setGMInWindowDecay(decay);
  testing::integrateMeasurements(testing::SomeMeasurements(), &pim);
  return pim;
}

std::pair<Matrix, Matrix> gmBiasJacobianNumericVsAnalytic(bool decay) {
  Matrix96 H;
  gmPim(kGMBiasHat, decay).biasCorrectedDelta(kGMBiasHat, H);
  std::function<Vector9(const GMBias&)> f = [&](const GMBias& b) {
    return Se23::Logmap(gmPim(b, decay).deltaXij());
  };
  return {numericalDerivative11<Vector9, GMBias>(f, kGMBiasHat), Matrix(H)};
}
}  // namespace

TEST(ManifoldPreintegrationSE23, GMBiasJacobianVsReintegration_Decay) {
  auto r = gmBiasJacobianNumericVsAnalytic(true);
  EXPECT(assert_equal(r.first, r.second, 1e-5));
}

TEST(ManifoldPreintegrationSE23, GMBiasJacobianVsReintegration_Frozen) {
  auto r = gmBiasJacobianNumericVsAnalytic(false);
  EXPECT(assert_equal(r.first, r.second, 1e-5));
}

// Decay on vs off must give different means, and decay with a huge tau must
// reduce to the frozen mean.
TEST(ManifoldPreintegrationSE23, GMDecayMean) {
  const Vector9 on = Se23::Logmap(gmPim(kGMBiasHat, true).deltaXij());
  const Vector9 off = Se23::Logmap(gmPim(kGMBiasHat, false).deltaXij());
  EXPECT((on - off).norm() > 1e-4);
  const GMBias slow(kGMBiasHat.accelerometer(), kGMBiasHat.gyroscope(), 1e12,
                    1e12);
  EXPECT(assert_equal(Se23::Logmap(gmPim(slow, false).deltaXij()),
                      Se23::Logmap(gmPim(slow, true).deltaXij()),
                      1e-9));
}

/* ************************************************************************* */
// The two increment models must agree exactly when omega == 0 (J_l(0)=I,
// C_hat(0,dt)=dt^2/2 I), a sanity check on the ConstantBodyImu math.
TEST(ManifoldPreintegrationSE23, SimpleFullAgreeZeroOmega) {
  auto p = std::make_shared<PreintegrationParams>(Vector3(0, 0, 9.81));
  ManifoldPreintegrationSE23<> pimS(p, Bias(), SE23IncrementModel::SimpleGlobalAcc);
  ManifoldPreintegrationSE23<> pimF(p, Bias(), SE23IncrementModel::ConstantBodyImu);
  const Vector3 acc(0.3, -0.2, 0.1), omega = Vector3::Zero();
  for (int i = 0; i < 50; ++i) {
    pimS.integrateMeasurement(acc, omega, 0.01);
    pimF.integrateMeasurement(acc, omega, 0.01);
  }
  EXPECT(assert_equal(pimS.deltaXij(), pimF.deltaXij(), 1e-12));
}

/* ************************************************************************* */
// predict()/computeError() Jacobians for the ConstantBodyImu increment model.
TEST(ManifoldPreintegrationSE23, FullModelPredictJacobians) {
  testing::SomeMeasurements measurements;
  ManifoldPreintegrationSE23<> pim(testing::Params(), Bias(),
                                   SE23IncrementModel::ConstantBodyImu);
  testing::integrateMeasurements(measurements, &pim);

  const Se23 x1(Rot3::Yaw(0.2), Vector3(0.4, -0.1, 0.05),
                         Point3(0.3, -0.2, 0.1));
  const Bias bias(Vector3(0.01, -0.02, 0.005), Vector3(-0.001, 0.002, 0.003));

  Matrix9 aH1;
  Matrix96 aH2;
  pim.predict(x1, bias, aH1, aH2);
  std::function<Se23(const Se23&, const Bias&)> f =
      [&](const Se23& s, const Bias& b) { return pim.predict(s, b); };
  EXPECT(assert_equal(numericalDerivative21(f, x1, bias), aH1, 1e-5));
  EXPECT(assert_equal(numericalDerivative22(f, x1, bias), aH2, 1e-5));
}

/* ************************************************************************* */
// The ConstantBodyImu model must reproduce the constant-body-force trajectory
// (its own assumption) at zero noise/bias -- this is the ~1.7 m position bug.
// Truth is an INDEPENDENT fine numerical integration (no kernel helpers).
TEST(ManifoldPreintegrationSE23, FullModelReproducesConstantBodyTruth) {
  auto p = std::make_shared<PreintegrationParams>(Vector3::Zero());  // no gravity
  p->gyroscopeCovariance = 1e-10 * I_3x3;
  p->accelerometerCovariance = 1e-10 * I_3x3;
  p->integrationCovariance = 1e-10 * I_3x3;
  ManifoldPreintegrationSE23<> pim(p, Bias(),
                                   SE23IncrementModel::ConstantBodyImu);
  const Vector3 acc(0.3, -0.2, 0.1), omega(0.4, -0.3, 0.6);  // real rotation
  const double dt = 0.01;
  const int N = 100;
  const double T = N * dt;
  for (int i = 0; i < N; ++i) pim.integrateMeasurement(acc, omega, dt);
  const Se23 x = pim.predict(Se23(), Bias());

  // v(t) = int_0^t R(s) acc ds, p(t) = int_0^t v ds, R(t) = Exp(omega t).
  const int Nf = 100000;
  const double h = T / Nf;
  Vector3 v_t = Vector3::Zero(), p_t = Vector3::Zero();
  for (int k = 0; k < Nf; ++k) {
    const Vector3 Rf = Rot3::Expmap(omega * ((k + 0.5) * h)) * acc;
    p_t += (v_t + 0.5 * Rf * h) * h;
    v_t += Rf * h;
  }
  EXPECT(assert_equal(Rot3::Expmap(omega * T), x.rotation(), 1e-9));
  EXPECT(assert_equal(v_t, x.x(0), 1e-4));
  EXPECT(assert_equal(Point3(p_t), x.x(1), 1e-4));
}

/* ************************************************************************* */
// Full-model bias Jacobian at LARGE omega (where the old d_p kernel was wrong):
// analytic J_bias vs FD of re-integration.
TEST(ManifoldPreintegrationSE23, FullModelBiasJacobianLargeOmega) {
  const Bias biasHat(Vector3(0.01, -0.02, 0.005),
                     Vector3(-0.003, 0.004, 0.002));
  auto build = [](const Bias& b) {
    ManifoldPreintegrationSE23<> pim(testing::Params(), b,
                                     SE23IncrementModel::ConstantBodyImu);
    const Vector3 acc(0.05, 0.09, 0.01), omega(0.4, -0.3, 0.6);
    for (int i = 0; i < 30; ++i) pim.integrateMeasurement(acc, omega, 0.01);
    return pim;
  };
  auto pim = build(biasHat);
  Matrix96 H;
  pim.biasCorrectedDelta(biasHat, H);
  std::function<Vector9(const Bias&)> f = [&](const Bias& b) {
    return Se23::Logmap(build(b).deltaXij());
  };
  EXPECT(assert_equal(numericalDerivative11<Vector9, Bias>(f, biasHat),
                      Matrix(H), 1e-5));
}

/* ************************************************************************* */
// Rotating navigation frame (omegaCoriolis set): check predict() Jacobians.
// A large rate (0.1 rad/s) makes the Earth-rotation terms visible.
static std::shared_ptr<PreintegrationParams> RotatingParams(
    const Vector3& omega) {
  auto p = std::make_shared<PreintegrationParams>(*testing::Params());
  p->omegaCoriolis = omega;
  return p;
}

TEST(ManifoldPreintegrationSE23, RotatingPredictJacobians) {
  testing::SomeMeasurements measurements;
  ManifoldPreintegrationSE23<> pim(RotatingParams(Vector3(0.02, -0.05, 0.1)));
  testing::integrateMeasurements(measurements, &pim);

  const Se23 x1(Rot3::Ypr(0.2, -0.1, 0.3), Vector3(3.0, -1.0, 0.5),
                Point3(30.0, -20.0, 10.0));
  const Bias bias(Vector3(0.01, -0.02, 0.005), Vector3(-0.001, 0.002, 0.003));

  Matrix9 aH1;
  Matrix96 aH2;
  pim.predict(x1, bias, aH1, aH2);
  std::function<Se23(const Se23&, const Bias&)> f =
      [&pim](const Se23& x, const Bias& b) { return pim.predict(x, b, {}, {}); };
  EXPECT(assert_equal(numericalDerivative21(f, x1, bias), aH1, 1e-5));
  EXPECT(assert_equal(numericalDerivative22(f, x1, bias), aH2, 1e-5));
}

/* ************************************************************************* */
// Rotating prediction must agree with the stock NavState rotating prediction
// (NavState::predictPIM via PreintegratedImuMeasurements). One IMU sample
// only: the two preintegrators then give the same increment, so any
// difference comes from the rotating-frame prediction.
TEST(ManifoldPreintegrationSE23, RotatingMatchesNavState) {
  const auto p = RotatingParams(Vector3(0.02, -0.05, 0.1));
  ManifoldPreintegrationSE23<> pim(p);
  PreintegratedImuMeasurements pimNav(p);
  const Vector3 acc(0.3, -0.2, 9.9), omega(0.1, -0.2, 0.3);
  pim.integrateMeasurement(acc, omega, 0.5);
  pimNav.integrateMeasurement(acc, omega, 0.5);

  const Rot3 R1 = Rot3::Ypr(0.2, -0.1, 0.3);
  const Vector3 v1(3.0, -1.0, 0.5);
  const Point3 p1(30.0, -20.0, 10.0);
  // Zero bias: the two classes use different first-order bias corrections.
  const Bias bias;

  const Se23 x2 = pim.predict(Se23(R1, v1, p1), bias);
  const NavState n2 = pimNav.predict(NavState(R1, p1, v1), bias);
  EXPECT(assert_equal(n2.attitude(), x2.rotation(), 1e-9));
  EXPECT(assert_equal(n2.velocity(), x2.x(0), 1e-9));
  EXPECT(assert_equal(n2.position(), x2.x(1), 1e-9));
}

/* ************************************************************************* */
// Physical check: a body at rest in ECEF. The IMU measures the Earth rate and
// the reaction to gravitation minus centrifugal acceleration. The rotating
// prediction must keep the state at rest.
TEST(ManifoldPreintegrationSE23, RotatingStationaryEcef) {
  const Vector3 omegaIE(0, 0, 7.292115e-5);
  const Point3 r(3.0e6, 1.0e6, 5.4e6);
  const Vector3 gamma = -9.8 * r.normalized();  // gravitation only
  const Rot3 R = Rot3::Ypr(0.3, 0.2, -0.1);
  const Vector3 omegaBody = R.unrotate(omegaIE);
  const Vector3 f = R.unrotate(omegaIE.cross(omegaIE.cross(r)) - gamma);

  auto p = RotatingParams(omegaIE);
  p->n_gravity = gamma;
  // ConstantBodyImu is exact for constant body-frame measurements.
  ManifoldPreintegrationSE23<> pim(p, Bias(),
                                   SE23IncrementModel::ConstantBodyImu);
  const double dt = 0.01;
  for (int k = 0; k < 1000; ++k) pim.integrateMeasurement(f, omegaBody, dt);

  const Se23 x1(R, Vector3::Zero(), r);
  const Se23 x2 = pim.predict(x1, Bias());
  EXPECT(assert_equal(R, x2.rotation(), 1e-9));
  EXPECT(assert_equal(Vector3(Vector3::Zero()), x2.x(0), 1e-6));
  EXPECT(assert_equal(r, x2.x(1), 1e-5));
}

/* ************************************************************************* */
// Gravity along the nominal path. (1) Constant gravity must give the closed
// form W of the rotating prediction. (2) A 600 s flight in ECEF with
// point-mass gravity: one long PIM must match the truth from one-step PIMs,
// each with the gravity at its start position.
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
}  // namespace

TEST(ManifoldPreintegrationSE23, AlongPathConstantGravity) {
  const Vector3 g(0.3, -0.2, -9.8);
  auto p = RotatingParams(kOmegaIE);
  p->n_gravity = g;
  ManifoldPreintegrationSE23<> pimClosed(p), pimPath(p);
  const Se23 x1(Rot3::Ypr(0.2, -0.1, 0.3), Vector3(3.0, -1.0, 0.5),
                Point3(3.0e6, 1.0e6, 5.4e6));
  pimPath.setGravityAlongPath(x1, [&g](const Point3&) { return g; });
  testing::SomeMeasurements measurements;
  testing::integrateMeasurements(measurements, &pimClosed);
  testing::integrateMeasurements(measurements, &pimPath);
  EXPECT(assert_equal(pimClosed.predict(x1, Bias()), pimPath.predict(x1, Bias()),
                      1e-9));
}

TEST(ManifoldPreintegrationSE23, AlongPathMovingEcef) {
  const Point3 r0(3.0e6, 1.0e6, 5.4e6);
  const Rot3 R0 = Rot3::Ypr(0.3, 0.2, -0.1);
  const Vector3 v0 = 75.0 * kOmegaIE.cross(r0).normalized();  // eastward
  const Vector3 f = R0.unrotate(-pointMassGravity(r0));
  const Vector3 w = R0.unrotate(kOmegaIE) + Vector3(0, 0, 0.002);
  const double dt = 0.01;
  const int N = 60000;  // 600 s
  const Se23 x0(R0, v0, r0);

  // Truth: one-step PIMs with the gravity at the start of each step.
  Se23 truth = x0;
  for (int k = 0; k < N; ++k) {
    auto pk = RotatingParams(kOmegaIE);
    pk->n_gravity = pointMassGravity(truth.x(1));
    ManifoldPreintegrationSE23<> step(pk, Bias(),
                                      SE23IncrementModel::ConstantBodyImu);
    step.integrateMeasurement(f, w, dt);
    truth = step.predict(truth, Bias());
  }

  auto p = RotatingParams(kOmegaIE);
  p->n_gravity = pointMassGravity(r0);
  ManifoldPreintegrationSE23<> pimPath(p, Bias(),
                                       SE23IncrementModel::ConstantBodyImu);
  ManifoldPreintegrationSE23<> pimStart(p, Bias(),
                                        SE23IncrementModel::ConstantBodyImu);
  pimPath.setGravityAlongPath(x0, pointMassGravity);
  for (int k = 0; k < N; ++k) {
    pimPath.integrateMeasurement(f, w, dt);
    pimStart.integrateMeasurement(f, w, dt);
  }
  const Se23 path = pimPath.predict(x0, Bias());
  const Se23 start = pimStart.predict(x0, Bias());
  EXPECT(assert_equal(truth.x(1), path.x(1), 1e-3));
  EXPECT(assert_equal(truth.x(0), path.x(0), 1e-5));
  // Gravity fixed at the start position is far off after 600 s.
  EXPECT((truth.x(1) - start.x(1)).norm() > 100.0);
}

/* ************************************************************************* */
// Gravity along the nominal path with the gravity gradient: W is coupled to
// X_i to first order. (1) predict() Jacobians. (2) A 600 s ECEF flight from
// a nominal start 500 m, 0.5 m/s and 1 mrad off the true start: the coupled
// prediction must be much closer to the truth than the uncoupled one.
TEST(ManifoldPreintegrationSE23, AlongPathCoupledJacobians) {
  const Point3 r0(3.0e6, 1.0e6, 5.4e6);
  const Se23 xNom(Rot3::Ypr(0.3, 0.2, -0.1),
                  75.0 * kOmegaIE.cross(r0).normalized(), r0);
  auto p = RotatingParams(kOmegaIE);
  ManifoldPreintegrationSE23<> pim(p);
  pim.setGravityAlongPath(xNom, pointMassGravity, pointMassGradient);
  const Vector3 f = xNom.rotation().unrotate(-pointMassGravity(r0));
  for (int k = 0; k < 2000; ++k)
    pim.integrateMeasurement(f, Vector3(0.001, -0.002, 0.003), 0.01);

  Vector9 offset;
  offset << 0.001, -0.002, 0.001, 0.5, -0.3, 0.2, 300.0, -200.0, 100.0;
  const Se23 x1 = xNom.retract(offset);
  const Bias bias(Vector3(0.01, -0.02, 0.005), Vector3(-0.001, 0.002, 0.003));
  Matrix9 aH1;
  Matrix96 aH2;
  pim.predict(x1, bias, aH1, aH2);
  std::function<Se23(const Se23&, const Bias&)> fp =
      [&pim](const Se23& x, const Bias& b) { return pim.predict(x, b, {}, {}); };
  // ECEF positions (~6e6 m): a step of 1e-5 gives ~1e-4 rounding noise in
  // the finite differences, so use 1e-3 and compare relative to the norm.
  const Matrix nH1 = numericalDerivative21(fp, x1, bias, 1e-3);
  const Matrix nH2 = numericalDerivative22(fp, x1, bias, 1e-3);
  EXPECT((nH1 - aH1).norm() < 1e-6 * aH1.norm());
  EXPECT((nH2 - aH2).norm() < 1e-6 * aH2.norm());
}

TEST(ManifoldPreintegrationSE23, AlongPathCoupledOffsetStart) {
  const Point3 r0(3.0e6, 1.0e6, 5.4e6);
  const Rot3 R0 = Rot3::Ypr(0.3, 0.2, -0.1);
  const Se23 x0(R0, 75.0 * kOmegaIE.cross(r0).normalized(), r0);
  const Vector3 f = R0.unrotate(-pointMassGravity(r0));
  const Vector3 w = R0.unrotate(kOmegaIE) + Vector3(0, 0, 0.002);
  const double dt = 0.01;
  const int N = 60000;  // 600 s

  Se23 truth = x0;
  for (int k = 0; k < N; ++k) {
    auto pk = RotatingParams(kOmegaIE);
    pk->n_gravity = pointMassGravity(truth.x(1));
    ManifoldPreintegrationSE23<> step(pk, Bias(),
                                      SE23IncrementModel::ConstantBodyImu);
    step.integrateMeasurement(f, w, dt);
    truth = step.predict(truth, Bias());
  }

  Vector9 offset;
  offset << 0.001, 0.0, 0.0, 0.5, 0.0, 0.0, 500.0, 0.0, 0.0;
  const Se23 xNom = x0.retract(offset);
  auto p = RotatingParams(kOmegaIE);
  ManifoldPreintegrationSE23<> coupled(p, Bias(),
                                       SE23IncrementModel::ConstantBodyImu);
  ManifoldPreintegrationSE23<> uncoupled(p, Bias(),
                                         SE23IncrementModel::ConstantBodyImu);
  coupled.setGravityAlongPath(xNom, pointMassGravity, pointMassGradient);
  uncoupled.setGravityAlongPath(xNom, pointMassGravity);
  for (int k = 0; k < N; ++k) {
    coupled.integrateMeasurement(f, w, dt);
    uncoupled.integrateMeasurement(f, w, dt);
  }
  const double eC = (coupled.predict(x0, Bias()).x(1) - truth.x(1)).norm();
  const double eU = (uncoupled.predict(x0, Bias()).x(1) - truth.x(1)).norm();
  EXPECT(eC < 0.01 * eU);
}

/* ************************************************************************* */
int main() {
  TestResult tr;
  return TestRegistry::runAllTests(tr);
}
/* ************************************************************************* */
