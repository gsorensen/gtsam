/* ----------------------------------------------------------------------------
 * GTSAM Copyright 2010, Georgia Tech Research Corporation,
 * Atlanta, Georgia 30332-0415
 * All Rights Reserved
 * See LICENSE for the license information
 * -------------------------------------------------------------------------- */

/**
 * @file    testCombinedImuFactor2.cpp
 * @brief   Unit tests for CombinedImuFactor2 (SE_2(3), Se23, bias-templated).
 */

#include <gtsam/base/numericalDerivative.h>
#include <gtsam/navigation/CombinedImuFactor2.h>
#include <gtsam/navigation/CombinedImuFactorGM.h>

#include <CppUnitLite/TestHarness.h>

#include <random>

#include "imuFactorTesting.h"

using namespace std::placeholders;

namespace {

using GMBias = imuBias::GaussMarkovBias;
using PIM_CB = PreintegratedCombinedMeasurements2T<
    ManifoldPreintegrationSE23<imuBias::ConstantBias>, imuBias::ConstantBias>;
using PIM_GM =
    PreintegratedCombinedMeasurements2T<ManifoldPreintegrationSE23<GMBias>,
                                        GMBias>;
using Factor_CB = CombinedImuFactor2T<PIM_CB, imuBias::ConstantBias>;
using Factor_GM = CombinedImuFactor2T<PIM_GM, GMBias>;

std::shared_ptr<PreintegrationCombinedParamsT<imuBias::ConstantBias>>
CombinedParamsCB() {
  auto p = PreintegrationCombinedParamsT<
      imuBias::ConstantBias>::MakeSharedD(kGravity);
  p->gyroscopeCovariance = kGyroSigma * kGyroSigma * I_3x3;
  p->accelerometerCovariance = kAccelSigma * kAccelSigma * I_3x3;
  p->integrationCovariance = 1e-6 * I_3x3;
  p->biasAccCovariance = 1e-6 * I_3x3;
  p->biasOmegaCovariance = 1e-7 * I_3x3;
  return p;
}

std::shared_ptr<PreintegrationCombinedParamsT<GMBias>> CombinedParamsGM() {
  auto p = PreintegrationCombinedParamsT<GMBias>::MakeSharedD(kGravity);
  p->gyroscopeCovariance = kGyroSigma * kGyroSigma * I_3x3;
  p->accelerometerCovariance = kAccelSigma * kAccelSigma * I_3x3;
  p->integrationCovariance = 1e-6 * I_3x3;
  p->biasAccCovariance = 1e-6 * I_3x3;
  p->biasOmegaCovariance = 1e-7 * I_3x3;
  return p;
}

}  // namespace

/* ************************************************************************* */
// The three covariance methods must all yield SPD covariances; Ours and Van
// Loan agree to high order, Brossard is close but measurably different.
TEST(CombinedImuFactor2, CovarianceMethodsAgree) {
  auto p = CombinedParamsCB();
  testing::SomeMeasurements ms;
  auto build = [&](SE23CovarianceMethod m) {
    PIM_CB pim(p, imuBias::ConstantBias(),
               Eigen::Matrix<double, 15, 15>::Zero(),
               SE23IncrementModel::SimpleGlobalAcc, m);
    for (const auto& x : ms) pim.integrateMeasurement(x.acc, x.gyro, x.dt);
    return Matrix(pim.preintMeasCov());
  };
  const Matrix Qb = build(SE23CovarianceMethod::Brossard);
  const Matrix Qo = build(SE23CovarianceMethod::Ours);
  const Matrix Qv = build(SE23CovarianceMethod::VanLoan);

  for (const Matrix* Q : {&Qb, &Qo, &Qv}) {
    Eigen::LLT<Matrix> llt(*Q);
    EXPECT(llt.info() == Eigen::Success);  // SPD
  }
  // Ours ~= VanLoan (both high order) at dt = 0.01.
  EXPECT((Qv - Qo).norm() / Qv.norm() < 1e-6);
  // Brossard in the same ballpark but distinct (Jensen deficit, O(dt^3)).
  const double relB = (Qv - Qb).norm() / Qv.norm();
  EXPECT(relB < 0.05);
  EXPECT(relB > 1e-9);
}

/* ************************************************************************* */
// Zero residual at the predicted state.
TEST(CombinedImuFactor2, ZeroResidualAtPrediction) {
  auto p = CombinedParamsCB();
  PIM_CB pim(p);
  testing::SomeMeasurements measurements;
  for (const auto& m : measurements) pim.integrateMeasurement(m.acc, m.gyro, m.dt);

  const Se23 x1(Rot3::Ypr(0.1, -0.2, 0.3), Vector3(0.3, 0.1, -0.05),
                         Point3(0.5, -0.3, 0.2));
  const Bias bias;
  const Se23 x2 = pim.predict(x1, bias);

  Factor_CB factor(X(1), X(2), B(1), B(2), pim);
  const Vector r = factor.evaluateError(x1, x2, bias, bias, nullptr, nullptr,
                                        nullptr, nullptr);
  EXPECT_LONGS_EQUAL(15, r.size());
  EXPECT(assert_equal(Vector(Vector::Zero(15)), Vector(r), 1e-8));
}

/* ************************************************************************* */
// Numerical Jacobians — ConstantBias.
TEST(CombinedImuFactor2, JacobiansConstantBias) {
  auto p = CombinedParamsCB();
  PIM_CB pim(p);
  testing::SomeMeasurements measurements;
  for (const auto& m : measurements) pim.integrateMeasurement(m.acc, m.gyro, m.dt);

  Factor_CB factor(X(1), X(2), B(1), B(2), pim);

  const Se23 x1(Rot3::Yaw(0.15), Vector3(0.2, -0.1, 0.05),
                         Point3(0.5, -0.2, 0.1));
  const Se23 x2 = pim.predict(x1, Bias());
  const Bias bias_i(Vector3(0.01, -0.02, 0.005),
                    Vector3(-0.001, 0.002, 0.003));
  const Bias bias_j(Vector3(0.015, -0.018, 0.004),
                    Vector3(-0.0012, 0.0021, 0.0032));

  Matrix H1, H2, H3, H4;
  factor.evaluateError(x1, x2, bias_i, bias_j, &H1, &H2, &H3, &H4);

  std::function<Vector(const Se23&, const Se23&, const Bias&,
                       const Bias&)>
      f = [&](const Se23& a, const Se23& b, const Bias& c,
              const Bias& d) {
        return factor.evaluateError(a, b, c, d, nullptr, nullptr, nullptr,
                                    nullptr);
      };

  EXPECT(assert_equal(numericalDerivative41<Vector, Se23, Se23,
                                            Bias, Bias>(f, x1, x2, bias_i,
                                                        bias_j),
                      H1, 1e-4));
  EXPECT(assert_equal(numericalDerivative42<Vector, Se23, Se23,
                                            Bias, Bias>(f, x1, x2, bias_i,
                                                        bias_j),
                      H2, 1e-4));
  EXPECT(assert_equal(numericalDerivative43<Vector, Se23, Se23,
                                            Bias, Bias>(f, x1, x2, bias_i,
                                                        bias_j),
                      H3, 1e-4));
  EXPECT(assert_equal(numericalDerivative44<Vector, Se23, Se23,
                                            Bias, Bias>(f, x1, x2, bias_i,
                                                        bias_j),
                      H4, 1e-4));
}

/* ************************************************************************* */
// Numerical Jacobians — GaussMarkovBias.
TEST(CombinedImuFactor2, JacobiansGaussMarkovBias) {
  auto p = CombinedParamsGM();
  const double tauAcc = 600.0, tauGyro = 1200.0;
  GMBias biasHat(Z_3x1, Z_3x1, tauAcc, tauGyro);
  PIM_GM pim(p, biasHat);
  testing::SomeMeasurements measurements;
  for (const auto& m : measurements) pim.integrateMeasurement(m.acc, m.gyro, m.dt);

  Factor_GM factor(X(1), X(2), B(1), B(2), pim);

  const Se23 x1(Rot3::Yaw(0.1), Vector3(0.2, -0.1, 0.0),
                         Point3(0.3, -0.1, 0.05));
  const Se23 x2 = pim.predict(x1, biasHat);
  const GMBias bias_i(Vector3(0.01, -0.02, 0.005),
                      Vector3(-0.001, 0.002, 0.003), tauAcc, tauGyro);
  const GMBias bias_j(Vector3(0.012, -0.018, 0.006),
                      Vector3(-0.0011, 0.0019, 0.0028), tauAcc, tauGyro);

  Matrix H1, H2, H3, H4;
  factor.evaluateError(x1, x2, bias_i, bias_j, &H1, &H2, &H3, &H4);

  std::function<Vector(const Se23&, const Se23&, const GMBias&,
                       const GMBias&)>
      f = [&](const Se23& a, const Se23& b,
              const GMBias& c, const GMBias& d) {
        return factor.evaluateError(a, b, c, d, nullptr, nullptr, nullptr,
                                    nullptr);
      };

  EXPECT(assert_equal(numericalDerivative41<Vector, Se23, Se23,
                                            GMBias, GMBias>(f, x1, x2, bias_i,
                                                            bias_j),
                      H1, 1e-4));
  EXPECT(assert_equal(numericalDerivative42<Vector, Se23, Se23,
                                            GMBias, GMBias>(f, x1, x2, bias_i,
                                                            bias_j),
                      H2, 1e-4));
  EXPECT(assert_equal(numericalDerivative43<Vector, Se23, Se23,
                                            GMBias, GMBias>(f, x1, x2, bias_i,
                                                            bias_j),
                      H3, 1e-4));
  EXPECT(assert_equal(numericalDerivative44<Vector, Se23, Se23,
                                            GMBias, GMBias>(f, x1, x2, bias_i,
                                                            bias_j),
                      H4, 1e-4));
}

/* ************************************************************************* */
// Covariance block-layout pin-down. After integration the preintMeasCov_ is
// [theta, nu, rho, bias_acc, bias_gyro] (15x15). Verify structural properties:
//   - symmetric, positive-diagonal.
//   - the (rho, rho) block (rows/cols 6..8) is strictly larger in trace than
//     the (bias_gyro, bias_gyro) block because rho has both acc noise AND
//     integration covariance injection.
TEST(CombinedImuFactor2, CovarianceLayout) {
  auto p = CombinedParamsCB();
  PIM_CB pim(p);
  testing::SomeMeasurements measurements;
  for (const auto& m : measurements) pim.integrateMeasurement(m.acc, m.gyro, m.dt);

  const Matrix M = pim.preintMeasCov();
  EXPECT_LONGS_EQUAL(15, M.rows());
  EXPECT_LONGS_EQUAL(15, M.cols());
  EXPECT(assert_equal(Matrix(M), Matrix(M.transpose()), 1e-12));

  for (int i = 0; i < 15; ++i) EXPECT(M(i, i) > 0.0);

  const double trRho = M.block<3, 3>(6, 6).trace();
  const double trBg = M.block<3, 3>(12, 12).trace();
  EXPECT(trRho > trBg);
}

/* ************************************************************************* */
// residualCovarianceAt() is J * preintMeasCov() * J^T with J = -I on the
// bias rows and, in a rotating frame, d(X_pred)/d(Delta) of
// predictRotating() at the predicted attitude on the pose rows.
TEST(CombinedImuFactor2, RotatingResidualCovariance) {
  Matrix J = Matrix::Identity(15, 15);
  J.bottomRightCorner<6, 6>() = -I_6x6;

  auto p = CombinedParamsCB();
  PIM_CB pimInertial(p);
  testing::SomeMeasurements measurements;
  for (const auto& m : measurements)
    pimInertial.integrateMeasurement(m.acc, m.gyro, m.dt);
  EXPECT(assert_equal(Matrix(J * pimInertial.preintMeasCov() * J.transpose()),
                      pimInertial.residualCovarianceAt(Rot3::Yaw(0.4))));

  auto pr = std::make_shared<PreintegrationCombinedParamsT<
      imuBias::ConstantBias>>(*CombinedParamsCB());
  pr->omegaCoriolis = Vector3(0.02, -0.05, 0.1);
  PIM_CB pim(pr);
  for (const auto& m : measurements)
    pim.integrateMeasurement(m.acc, m.gyro, m.dt);

  const Se23 x1(Rot3::Ypr(0.2, -0.1, 0.3), Vector3(3.0, -1.0, 0.5),
                Point3(30.0, -20.0, 10.0));
  Matrix9 H_Delta;
  const Se23 x2 = pim.predictRotating(x1, pim.deltaXij(), *pr->omegaCoriolis,
                                      {}, H_Delta);
  J.block<9, 9>(0, 0) = H_Delta;
  EXPECT(assert_equal(Matrix(J * pim.preintMeasCov() * J.transpose()),
                      pim.residualCovarianceAt(x2.rotation()), 1e-12));
}

/* ************************************************************************* */
// Monte Carlo consistency of the factor noise model over a 30 s interval with
// IMU noise and a bias random walk: the mean of r^T Sigma^-1 r over the runs
// must be close to 15 (it was ~80 when the pose-bias cross-covariances had
// the wrong sign). Both combined factors, ConstantBias.
namespace {
template <class MakePim, class Residual>
double meanNees(MakePim makePim, Residual residual) {
  const double dt = 0.01, sv = 3e-4, sq = 1.5e-6, sba = 8e-5, sbg = 2e-8;
  const int N = 3000, M = 200;
  std::mt19937 gen(7);
  std::normal_distribution<double> nd;
  auto rn = [&]() { return Vector3(nd(gen), nd(gen), nd(gen)); };
  auto measured = [](int k, Vector3& f, Vector3& w) {
    const double t = 0.01 * k;
    w = Vector3(0.01 * std::sin(0.05 * t), 0.005, 0.02);
    f = Vector3(0.3 * std::sin(0.02 * t), 1.2, -9.81);
  };
  auto clean = makePim(sv, sq, sba, sbg);
  for (int k = 0; k < N; ++k) {
    Vector3 f, w;
    measured(k, f, w);
    clean.integrateMeasurement(f, w, dt);
  }
  double nees = 0;
  for (int m = 0; m < M; ++m) {
    auto pim = makePim(sv, sq, sba, sbg);
    Vector3 ba = Vector3::Zero(), bg = Vector3::Zero();
    for (int k = 0; k < N; ++k) {
      Vector3 f, w;
      measured(k, f, w);
      pim.integrateMeasurement(f + ba + sv / std::sqrt(dt) * rn(),
                               w + bg + sq / std::sqrt(dt) * rn(), dt);
      ba += sba * std::sqrt(dt) * rn();
      bg += sbg * std::sqrt(dt) * rn();
    }
    nees += residual(clean, pim, imuBias::ConstantBias(ba, bg));
  }
  return nees / M;
}

template <class P>
std::shared_ptr<P> mcParams(double sv, double sq, double sba, double sbg) {
  auto p = P::MakeSharedD(9.81);
  p->accelerometerCovariance = sv * sv * I_3x3;
  p->gyroscopeCovariance = sq * sq * I_3x3;
  p->integrationCovariance = 1e-10 * I_3x3;
  p->biasAccCovariance = sba * sba * I_3x3;
  p->biasOmegaCovariance = sbg * sbg * I_3x3;
  return p;
}
}  // namespace

TEST(CombinedImuFactor2, MonteCarloResidualConsistency) {
  using CB = imuBias::ConstantBias;
  using Params = PreintegrationCombinedParamsT<CB>;
  const Se23 xi(Rot3::Ypr(0.3, 0.02, -0.01), Vector3(60, 0, 0),
                Point3(0, 0, -1000));
  auto makePim = [](double sv, double sq, double sba, double sbg) {
    return PIM_CB(mcParams<Params>(sv, sq, sba, sbg), CB(),
                  Eigen::Matrix<double, 15, 15>::Zero(),
                  SE23IncrementModel::ConstantBodyImu);
  };
  auto residual = [&xi](const PIM_CB& clean, const PIM_CB& pim, const CB& bj) {
    Values v;
    v.insert(0, xi);
    v.insert(1, clean.predict(xi, CB()));
    v.insert(2, CB());
    v.insert(3, bj);
    const Factor_CB factor(0, 1, 2, 3, pim);
    return 2.0 * factor.error(v);
  };
  const double nees = meanNees(makePim, residual);
  EXPECT(nees > 12.0 && nees < 18.0);
}

TEST(CombinedImuFactorGM, MonteCarloResidualConsistency) {
  using CB = imuBias::ConstantBias;
  using Params = PreintegrationCombinedParamsT<CB>;
  using PIM = PreintegratedCombinedMeasurementsGMT<ManifoldPreintegrationT<CB>, CB>;
  using Factor = CombinedImuFactorGMT<PIM, CB>;
  const NavState xi(Rot3::Ypr(0.3, 0.02, -0.01), Point3(0, 0, -1000),
                    Velocity3(60, 0, 0));
  auto makePim = [](double sv, double sq, double sba, double sbg) {
    return PIM(mcParams<Params>(sv, sq, sba, sbg), CB(),
               Eigen::Matrix<double, 15, 15>::Zero(), false);
  };
  auto residual = [&xi](const PIM& clean, const PIM& pim, const CB& bj) {
    const NavState xj = clean.predict(xi, CB());
    Values v;
    v.insert(0, xi.pose());
    v.insert(1, xi.v());
    v.insert(2, xj.pose());
    v.insert(3, xj.v());
    v.insert(4, CB());
    v.insert(5, bj);
    const Factor factor(0, 1, 2, 3, 4, 5, pim);
    return 2.0 * factor.error(v);
  };
  const double nees = meanNees(makePim, residual);
  EXPECT(nees > 12.0 && nees < 18.0);
}

/* ************************************************************************* */
// Gravity along the nominal path in a strong linear gravity field
// gamma(r) = g0 + Gamma (r - r0), Gamma = diag(-k, -k, 2k), k = 1e-3 1/s^2,
// so (sqrt(k) T)^2 = 0.9 over the 30 s interval. The truth is the clean
// preintegration along its own path. Check, for each velocity and position
// component, sqrt(sample variance of the residual / factor variance): close
// to 1 with the gravity gradient in the covariance transition, and clearly
// not 1 without it (W along the path, covariance without the gradient).
namespace {
const Matrix3 kGammaStrong = Vector3(-1e-3, -1e-3, 2e-3).asDiagonal();

// Ratio sqrt(diag(S) / diag(Sigma)) over the runs, S the sample covariance
// of the residual and Sigma the factor covariance, for the 9 navigation
// components. residual(clean, pim, b_j) returns (r, Sigma).
template <class MakePim, class Residual>
Vector9 residualSigmaRatio(MakePim makePim, Residual residual) {
  const double dt = 0.01, sv = 3e-4, sq = 1.5e-6, sba = 8e-5, sbg = 2e-8;
  const int N = 3000, M = 200;
  std::mt19937 gen(11);
  std::normal_distribution<double> nd;
  auto rn = [&]() { return Vector3(nd(gen), nd(gen), nd(gen)); };
  auto measured = [](int k, Vector3& f, Vector3& w) {
    const double t = 0.01 * k;
    w = Vector3(0.01 * std::sin(0.05 * t), 0.005, 0.02);
    f = Vector3(0.3 * std::sin(0.02 * t), 1.2, -9.81);
  };
  auto clean = makePim(sv, sq, sba, sbg);
  for (int k = 0; k < N; ++k) {
    Vector3 f, w;
    measured(k, f, w);
    clean.integrateMeasurement(f, w, dt);
  }
  Vector9 S = Vector9::Zero(), Sigma = Vector9::Zero();
  for (int m = 0; m < M; ++m) {
    auto pim = makePim(sv, sq, sba, sbg);
    Vector3 ba = Vector3::Zero(), bg = Vector3::Zero();
    for (int k = 0; k < N; ++k) {
      Vector3 f, w;
      measured(k, f, w);
      pim.integrateMeasurement(f + ba + sv / std::sqrt(dt) * rn(),
                               w + bg + sq / std::sqrt(dt) * rn(), dt);
      ba += sba * std::sqrt(dt) * rn();
      bg += sbg * std::sqrt(dt) * rn();
    }
    const auto [r, C] = residual(clean, pim, imuBias::ConstantBias(ba, bg));
    const Vector rv = r;
    const Vector cv = C.diagonal();
    S += rv.head(9).cwiseAbs2();
    Sigma += cv.head(9);
  }
  return (S.array() / Sigma.array()).sqrt();
}

// The velocity and position ratios (rows 3-8) are all within [lo, hi].
bool navRatiosWithin(const Vector9& ratio, double lo, double hi) {
  return (ratio.tail<6>().array() > lo).all() &&
         (ratio.tail<6>().array() < hi).all();
}
}  // namespace

TEST(CombinedImuFactor2, MonteCarloGravityGradientConsistency) {
  using CB = imuBias::ConstantBias;
  using Params = PreintegrationCombinedParamsT<CB>;
  const Se23 xi(Rot3::Ypr(0.3, 0.02, -0.01), Vector3(60, 0, 0),
                Point3(0, 0, -1000));
  auto gravity = [&xi](const Point3& r) {
    return Vector3(Vector3(0, 0, 9.81) + kGammaStrong * (r - xi.x(1)));
  };
  auto gradient = [](const Point3&) { return kGammaStrong; };
  for (const bool withGradient : {true, false}) {
    auto makePim = [&](double sv, double sq, double sba, double sbg) {
      PIM_CB pim(mcParams<Params>(sv, sq, sba, sbg), CB(),
                 Eigen::Matrix<double, 15, 15>::Zero(),
                 SE23IncrementModel::ConstantBodyImu);
      if (withGradient)
        pim.setGravityAlongPath(xi, gravity, gradient);
      else
        pim.setGravityAlongPath(xi, gravity);
      return pim;
    };
    auto residual = [&xi](const PIM_CB& clean, const PIM_CB& pim,
                          const CB& bj) {
      Values v;
      v.insert(0, xi);
      v.insert(1, clean.predict(xi, CB()));
      v.insert(2, CB());
      v.insert(3, bj);
      const Factor_CB factor(0, 1, 2, 3, pim);
      return std::make_pair(Vector(factor.unwhitenedError(v)),
                            Matrix(pim.residualCovariance()));
    };
    const Vector9 ratio = residualSigmaRatio(makePim, residual);
    if (withGradient) {
      EXPECT(navRatiosWithin(ratio, 0.85, 1.15));
    } else {
      EXPECT(!navRatiosWithin(ratio, 0.85, 1.15));
    }
  }
}

TEST(CombinedImuFactorGM, MonteCarloGravityGradientConsistency) {
  using CB = imuBias::ConstantBias;
  using Params = PreintegrationCombinedParamsT<CB>;
  using PIM = PreintegratedCombinedMeasurementsGMT<ManifoldPreintegrationT<CB>, CB>;
  using Factor = CombinedImuFactorGMT<PIM, CB>;
  const NavState xi(Rot3::Ypr(0.3, 0.02, -0.01), Point3(0, 0, -1000),
                    Velocity3(60, 0, 0));
  auto gravity = [&xi](const Point3& r) {
    return Vector3(Vector3(0, 0, 9.81) + kGammaStrong * (r - xi.position()));
  };
  auto gradient = [](const Point3&) { return kGammaStrong; };
  for (const bool withGradient : {true, false}) {
    auto makePim = [&](double sv, double sq, double sba, double sbg) {
      PIM pim(mcParams<Params>(sv, sq, sba, sbg), CB(),
              Eigen::Matrix<double, 15, 15>::Zero(), false);
      if (withGradient)
        pim.setGravityAlongPath(xi, gravity, gradient);
      else
        pim.setGravityAlongPath(xi, gravity);
      return pim;
    };
    auto residual = [&xi](const PIM& clean, const PIM& pim, const CB& bj) {
      const NavState xj = clean.predict(xi, CB());
      Values v;
      v.insert(0, xi.pose());
      v.insert(1, xi.v());
      v.insert(2, xj.pose());
      v.insert(3, xj.v());
      v.insert(4, CB());
      v.insert(5, bj);
      const Factor factor(0, 1, 2, 3, 4, 5, pim);
      return std::make_pair(Vector(factor.unwhitenedError(v)),
                            Matrix(pim.residualCovariance()));
    };
    const Vector9 ratio = residualSigmaRatio(makePim, residual);
    if (withGradient) {
      EXPECT(navRatiosWithin(ratio, 0.85, 1.15));
    } else {
      EXPECT(!navRatiosWithin(ratio, 0.85, 1.15));
    }
  }
}

/* ************************************************************************* */
int main() {
  TestResult tr;
  return TestRegistry::runAllTests(tr);
}
/* ************************************************************************* */
