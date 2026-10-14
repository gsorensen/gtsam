/**
 * @file testCovarianceFrames.cpp
 * @brief Monte Carlo check of CovarianceFrames.hpp: draw xi ~ N(0, P), apply
 * the GTSAM retraction X * Exp(xi) to Se23 and Pose3, and compare the sample
 * 1-sigma of the NED position/velocity and the Euler angles with sigmaNed /
 * sigmaEuler. This also checks that the marginal covariance is in the body
 * frame.
 */

#include <CppUnitLite/TestHarness.h>
#include <gtsam/geometry/ExtendedPose3.h>
#include <gtsam/geometry/Pose3.h>

#include <random>

#include "CovarianceFrames.hpp"
#include "utils.hpp"

using namespace gtsam;

namespace {

// Attitude with large roll, pitch and yaw, so that body and NED differ.
const Rot3 kR = Rot3::Ypr(2.1, 0.30, 0.45);  // yaw, pitch, roll [rad]
constexpr int kSamples = 200000;
constexpr double kRelTol = 0.02;  // 2 % on a sample 1-sigma

// Anisotropic SPD covariance of size n = 3 * blocks: each 3x3 block has the
// given sigmas in random axes (fixed seed). The blocks are not mixed, so
// the attitude stays small (first order valid).
Matrix randomCov(int n, const Vector& sigmas, unsigned seed) {
  std::mt19937 gen(seed);
  std::normal_distribution<double> nd;
  Matrix P = Matrix::Zero(n, n);
  for (int b = 0; b < n; b += 3) {
    Matrix A(3, 3);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) A(i, j) = nd(gen);
    Eigen::HouseholderQR<Matrix> qr(A);
    const Matrix Q = qr.householderQ();
    P.block(b, b, 3, 3) =
        Q * sigmas.segment(b, 3).cwiseAbs2().asDiagonal() * Q.transpose();
  }
  return P;
}

// Sample 1-sigma of n x 3 rows.
Eigen::Vector3d sampleSigma(const Eigen::MatrixXd& rows) {
  const Eigen::RowVector3d mean = rows.colwise().mean();
  return ((rows.rowwise() - mean).cwiseAbs2().colwise().sum() /
          (rows.rows() - 1))
      .cwiseSqrt()
      .transpose();
}

// True if each component agrees within kRelTol.
bool close(const Eigen::Vector3d& expected, const Eigen::Vector3d& got) {
  return ((got - expected).cwiseAbs().array() <=
          kRelTol * expected.array()).all();
}

// True if the raw diagonal (the old, frame-wrong output) differs by more than
// 10 % in some component, so that the test can see a frame error.
bool discriminates(const Eigen::Matrix3d& P, const Eigen::Vector3d& correct) {
  return ((P.diagonal().cwiseSqrt() - correct).cwiseAbs().array() >
          0.1 * correct.array()).any();
}

}  // namespace

/* ************************************************************************* */
TEST(CovarianceFrames, Se23) {
  // Tangent [theta, nu, rho]; small attitude, larger velocity/position.
  Vector s(9);
  s << 2e-3, 1e-3, 5e-3, 0.3, 0.1, 0.05, 3.0, 1.0, 0.5;
  const Matrix P = randomCov(9, s, 1);
  const Se23 X(kR, Vector3(10, -5, 1), Vector3(100, 200, -50));
  const Matrix L = P.llt().matrixL();

  std::mt19937 gen(2);
  std::normal_distribution<double> nd;
  Eigen::MatrixXd dp(kSamples, 3), dv(kSamples, 3), de(kSamples, 3);
  for (int i = 0; i < kSamples; ++i) {
    Vector z(9);
    for (int k = 0; k < 9; ++k) z(k) = nd(gen);
    const Se23 Xs = X.retract(L * z);
    dp.row(i) = (Xs.x(1) - X.x(1)).transpose();
    dv.row(i) = (Xs.x(0) - X.x(0)).transpose();
    const Rot3& Rs = Xs.rotation();
    de.row(i) << parnav::ssa(Rs.roll() - kR.roll()),
        parnav::ssa(Rs.pitch() - kR.pitch()), parnav::ssa(Rs.yaw() - kR.yaw());
  }
  const Eigen::Vector3d se = parnav::sigmaEuler(kR, P.block<3, 3>(0, 0));
  const Eigen::Vector3d sv = parnav::sigmaNed(kR, P.block<3, 3>(3, 3));
  const Eigen::Vector3d sp = parnav::sigmaNed(kR, P.block<3, 3>(6, 6));
  CHECK(close(se, sampleSigma(de)));
  CHECK(close(sv, sampleSigma(dv)));
  CHECK(close(sp, sampleSigma(dp)));
  CHECK(discriminates(P.block<3, 3>(0, 0), se));
  CHECK(discriminates(P.block<3, 3>(3, 3), sv));
  CHECK(discriminates(P.block<3, 3>(6, 6), sp));
}

/* ************************************************************************* */
TEST(CovarianceFrames, Pose3) {
  // Tangent [theta, rho].
  Vector s(6);
  s << 2e-3, 1e-3, 5e-3, 3.0, 1.0, 0.5;
  const Matrix P = randomCov(6, s, 3);
  const Pose3 X(kR, Point3(100, 200, -50));
  const Matrix L = P.llt().matrixL();

  std::mt19937 gen(4);
  std::normal_distribution<double> nd;
  Eigen::MatrixXd dp(kSamples, 3), de(kSamples, 3);
  for (int i = 0; i < kSamples; ++i) {
    Vector z(6);
    for (int k = 0; k < 6; ++k) z(k) = nd(gen);
    const Pose3 Xs = X.retract(L * z);
    dp.row(i) = (Xs.translation() - X.translation()).transpose();
    const Rot3 Rs = Xs.rotation();
    de.row(i) << parnav::ssa(Rs.roll() - kR.roll()),
        parnav::ssa(Rs.pitch() - kR.pitch()), parnav::ssa(Rs.yaw() - kR.yaw());
  }
  const Eigen::Vector3d se = parnav::sigmaEuler(kR, P.block<3, 3>(0, 0));
  const Eigen::Vector3d sp = parnav::sigmaNed(kR, P.block<3, 3>(3, 3));
  CHECK(close(se, sampleSigma(de)));
  CHECK(close(sp, sampleSigma(dp)));
  CHECK(discriminates(P.block<3, 3>(0, 0), se));
  CHECK(discriminates(P.block<3, 3>(3, 3), sp));
}

/* ************************************************************************* */
int main() {
  TestResult tr;
  return TestRegistry::runAllTests(tr);
}
