// Accuracy and speed regressions for the dense OEM solver paths in oem_solver.h.
//
// accuracy: every optimized result is compared with an independent formulation,
//           within a tolerance of a few ulp times the condition number.
// speed:    every optimized path is timed against the algorithm it replaced, in the
//           same process, and must keep a conservative share of its advantage.

#include <covariance_matrix.h>
#include <matpack.h>
#include <oem_solver.h>

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <memory>
#include <print>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>

namespace {
constexpr Numeric eps = std::numeric_limits<Numeric>::epsilon();

void require(bool condition, std::string_view what) {
  if (not condition) throw std::runtime_error(std::string(what));
}

//! Deterministic uniform values in [-1, 1).
struct Random {
  std::uint64_t state = 12345;
  Numeric       operator()() {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<Numeric>(state >> 11) * 0x1.0p-53 * 2 - 1;
  }
};

Matrix random_matrix(Index rows, Index cols, Random& uniform) {
  Matrix A(rows, cols);
  for (Index i = 0; i < rows; ++i)
    for (Index j = 0; j < cols; ++j) A[i, j] = uniform() / std::sqrt(static_cast<Numeric>(cols));
  return A;
}

Vector random_vector(Index size, Random& uniform) {
  Vector v(size);
  for (auto& value : v) value = uniform();
  return v;
}

//! Variances in [low, 4 low] with AR(1) correlation rho^|i-j|, which is positive definite;
//! rho = 0 gives a sparse diagonal covariance.
std::shared_ptr<const CovarianceMatrix> covariance(
    Index size, Numeric low, Numeric rho, bool precision, Random& uniform) {
  Vector deviation(size);
  for (auto& value : deviation) value = std::sqrt(low * (2.5 + 1.5 * uniform()));
  CovarianceMatrix S;
  if (rho == 0.0) {
    Vector variance  = deviation;
    variance        *= deviation;
    S.add_correlation(
        Block(Range(0, size), Range(0, size), {0, 0}, std::make_shared<Sparse>(Sparse::diagonal(variance))));
  } else {
    auto dense = std::make_shared<Matrix>(size, size);
    for (Index i = 0; i < size; ++i)
      for (Index j = 0; j < size; ++j)
        (*dense)[i, j] = deviation[i] * deviation[j] * std::pow(rho, static_cast<Numeric>(std::abs(i - j)));
    S.add_correlation(Block(Range(0, size), Range(0, size), {0, 0}, dense));
  }
  return S.prepared(precision);
}

//! LM damping diag(Sa^-1) in inverse form, as oemCalc builds it.
CovarianceMatrix damping_of(const CovarianceMatrix& Sa) {
  CovarianceMatrix D;
  const Index      n = Sa.nrows();
  D.add_correlation_inverse(
      Block(Range(0, n), Range(0, n), {0, 0}, std::make_shared<Sparse>(Sparse::diagonal(Sa.inverse_diagonal()))));
  return D;
}

Matrix full_symmetric(const Matrix& lower) {
  Matrix A = lower;
  for (Index i = 0; i < A.nrows(); ++i)
    for (Index j = i + 1; j < A.ncols(); ++j) A[i, j] = A[j, i];
  return A;
}

//! Condition number of a symmetric positive-definite matrix.
Numeric condition(const Matrix& A) {
  const Index n = A.nrows();
  Eigen::MatrixXd copy(n, n);
  for (Index i = 0; i < n; ++i)
    for (Index j = 0; j < n; ++j) copy(i, j) = A[i, j];
  const Eigen::VectorXd values = Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd>(copy, Eigen::EigenvaluesOnly).eigenvalues();
  require(values.minCoeff() > 0, "Reference system is not positive definite");
  return values.maxCoeff() / values.minCoeff();
}

template <typename T> Numeric max_abs(const T& a) {
  Numeric out = 0;
  for (auto value : a | by_elem) out = std::max(out, std::abs(value));
  return out;
}

template <typename T> Numeric relative_difference(const T& a, const T& b) {
  T difference  = a;
  difference   -= b;
  return max_abs(difference) / max_abs(b);
}

void check_close(Numeric difference, Numeric tolerance, std::string_view what) {
  std::println("{:<80} relative difference {:9.2e}, tolerance {:9.2e}", what, difference, tolerance);
  if (not(difference <= tolerance))
    throw std::runtime_error(std::format("{}: relative difference {:.3e} exceeds {:.3e}", what, difference, tolerance));
}

////////////////////////////////////////////////////////////////////////////////
// Replaced algorithms, kept as references
////////////////////////////////////////////////////////////////////////////////

//! K^T Se^-1 K + Sa^-1 by a general product, as the solver formed it before.
Matrix reference_hessian(const Matrix& K, const CovarianceMatrix& Se, const CovarianceMatrix& Sa) {
  const Index m = K.nrows(), n = K.ncols();
  Matrix      weighted(n, m), H(n, n);
  mult_inv(weighted, transpose(K), Se);
  mult(H, weighted, K);
  add_inv(H, Sa);
  return H;
}

//! (K^T Se^-1 K + Sa^-1)^-1 K^T Se^-1 by an explicit inverse, as oemCalc formed it before.
Matrix reference_state_gain(const Matrix& K, const CovarianceMatrix& Se, const CovarianceMatrix& Sa) {
  const Index m = K.nrows(), n = K.ncols();
  Matrix      weighted(n, m), H(n, n), inverse(n, n), G(n, m);
  mult_inv(weighted, transpose(K), Se);
  mult(H, weighted, K);
  add_inv(H, Sa);
  inv(inverse, H);
  mult(G, inverse, weighted);
  return G;
}

//! K Sa K^T + Se, the measurement-space system.
Matrix reference_measurement_matrix(const Matrix& K, const CovarianceMatrix& Se, const CovarianceMatrix& Sa) {
  const Index m = K.nrows(), n = K.ncols();
  Matrix      SaKT(n, m), M(m, m);
  mult(SaKT, Sa, transpose(K));
  mult(M, K, SaKT);
  StridedMatrixView{M} += Se;
  return M;
}

//! LU solve, as the direct solvers used before.
Vector lu_solve(const Matrix& A, const Vector& b) {
  Vector x(b.size());
  solve(x, A, b);
  return x;
}

////////////////////////////////////////////////////////////////////////////////
// Accuracy
////////////////////////////////////////////////////////////////////////////////

struct Case {
  std::string_view name;
  Index            n, m;
  Numeric          prior_rho, noise_rho;
};

void check_accuracy(const Case& c) {
  Random     uniform;
  const auto K  = random_matrix(c.m, c.n, uniform);
  const auto Sa = covariance(c.n, 0.25, c.prior_rho, true, uniform);
  const auto Se = covariance(c.m, 0.01, c.noise_rho, false, uniform);
  const auto label = [&](std::string_view what) { return std::format("{} ({})", what, c.name); };

  // Rounding is amplified by the solved system and by the noise covariance applied to K.
  const Matrix  H_ref  = reference_hessian(K, *Se, *Sa);
  const Numeric cond_e = condition(static_cast<Matrix>(*Se));
  const Numeric cond   = condition(H_ref) + cond_e;
  const Numeric tol    = 32 * static_cast<Numeric>(std::max(c.n, c.m)) * eps * cond;

  // Normal-equation matrix: the symmetric update (diagonal Se) or product (correlated Se), lower triangle.
  {
    const Matrix H = full_symmetric(oem::normal_equations_matrix(K, *Se, *Sa));
    check_close(relative_difference(H, H_ref), 16 * static_cast<Numeric>(c.m) * eps * cond_e, label("Normal-equation matrix"));
  }

  // Gains: Cholesky state form, reused factor and measurement form against the explicit inverse.
  const Matrix G_ref = reference_state_gain(K, *Se, *Sa);
  check_close(relative_difference(oem::state_gain(K, *Se, *Sa), G_ref), tol, label("State-space gain"));
  {
    Matrix factor = oem::normal_equations_matrix(K, *Se, *Sa);
    cholesky_inplace(factor);
    check_close(relative_difference(oem::state_gain(K, *Se, *Sa, &factor), G_ref), tol, label("Gain from reused factor"));
  }
  const Matrix  M_ref  = reference_measurement_matrix(K, *Se, *Sa);
  const Numeric cond_m = condition(M_ref);
  check_close(relative_difference(oem::measurement_gain(K, *Se, *Sa), G_ref),
              32 * static_cast<Numeric>(std::max(c.n, c.m)) * eps * (cond + cond_m),
              label("Measurement-space gain"));
  check_close(relative_difference(oem::gain(K, *Se, *Sa), G_ref),
              32 * static_cast<Numeric>(std::max(c.n, c.m)) * eps * (cond + cond_m),
              label("Gain of the cheaper form"));

  // State-space step solves, undamped and damped, against LU on the explicit system.
  const oem::LinearSolverSettings direct{};
  const CovarianceMatrix          D = damping_of(*Sa);
  const Vector                    b = random_vector(c.n, uniform);
  oem::StateSystem                state(K, *Se, *Sa, &D, direct);
  check_close(relative_difference(state.solve(b, 0.0), lu_solve(H_ref, b)), tol, label("Undamped state solve"));
  for (const Numeric lambda : {0.5, 30.0}) {
    Matrix scaled_damping  = D.get_inverse();
    scaled_damping        *= lambda;
    Matrix damped          = H_ref;
    damped                += scaled_damping;
    check_close(relative_difference(state.solve(b, lambda), lu_solve(damped, b)),
                32 * static_cast<Numeric>(c.n) * eps * condition(damped),
                label("Damped state solve"));
  }
  require(state.take_precision_factor().has_value(), label("Direct state solve kept no precision factor"));

  // Measurement-space step solves, unscaled and with noise scales, against LU.
  const Vector u     = random_vector(c.m, uniform);
  const auto   tol_m = 32 * static_cast<Numeric>(c.m) * eps * cond_m;
  {
    oem::MeasurementSystem measurement(K, *Se, *Sa, direct);
    check_close(relative_difference(measurement.solve(u, 0.0), lu_solve(M_ref, u)), tol_m, label("Measurement solve"));
  }
  {
    oem::LinearSolverSettings scaled{.measurement_scales = Vector(c.m)};
    for (Index i = 0; i < c.m; ++i) scaled.measurement_scales[i] = std::sqrt(Se->diagonal()[i]);
    oem::MeasurementSystem measurement(K, *Se, *Sa, scaled);
    check_close(relative_difference(measurement.solve(u, 0.0), lu_solve(M_ref, u)),
                tol_m,
                label("Noise-scaled measurement solve"));
  }
}

//! Adding a covariance or its inverse touches only stored entries; the sums must equal those
//! with the dense covariance, which operator Matrix() assembles independently.
void test_covariance_addition() {
  Random      uniform;
  const Index n1 = 40, n2 = 25, n = n1 + n2;
  Vector      variance(n1);
  for (auto& value : variance) value = 1.5 + uniform();
  auto coupling = std::make_shared<Sparse>(n1, n2);
  for (Index i = 0; i < n1; i += 3) coupling->rw(i, (5 * i) % n2) = 0.1 * uniform();
  CovarianceMatrix S;
  S.add_correlation(Block(Range(0, n1), Range(0, n1), {0, 0}, std::make_shared<Sparse>(Sparse::diagonal(variance))));
  S.add_correlation(Block(Range(n1, n2), Range(n1, n2), {1, 1}, std::make_shared<Matrix>(random_matrix(n2, n2, uniform))));
  S.add_correlation(Block(Range(0, n1), Range(n1, n2), {0, 1}, coupling));

  const Matrix A = random_matrix(n, n, uniform);
  Matrix       sparse_sum = A, dense_sum = A;
  StridedMatrixView{sparse_sum} += S;
  dense_sum += static_cast<Matrix>(S);
  check_close(relative_difference(sparse_sum, dense_sum), 0, "Covariance addition with sparse diagonal and cross blocks");

  // The inverse of a diagonal covariance is held as a sparse diagonal of reciprocals.
  CovarianceMatrix D;
  D.add_correlation(Block(Range(0, n1), Range(0, n1), {0, 0}, std::make_shared<Sparse>(Sparse::diagonal(variance))));
  const auto prepared = D.prepared(true);
  Matrix     with_inverse = random_matrix(n1, n1, uniform), expected = with_inverse;
  add_inv(with_inverse, *prepared);
  for (Index i = 0; i < n1; ++i) expected[i, i] += 1 / variance[i];
  check_close(relative_difference(with_inverse, expected), 4 * eps, "Diagonal precision addition");
}

void test_accuracy() {
  test_covariance_addition();
  // More measurements than states with diagonal noise (symmetric update), fewer with
  // correlated noise (general product), and a square diagonal case.
  for (const Case& c : {Case{"m > n, correlated prior, diagonal noise", 60, 150, 0.7, 0.0},
                        Case{"m < n, correlated prior and noise", 150, 40, 0.7, 0.5},
                        Case{"m = n, diagonal prior and noise", 80, 80, 0.0, 0.0}}) {
    check_accuracy(c);
  }
}

////////////////////////////////////////////////////////////////////////////////
// Speed
////////////////////////////////////////////////////////////////////////////////

template <typename F> double best_seconds(F&& f, int repetitions = 5) {
  double best = std::numeric_limits<double>::infinity();
  for (int r = 0; r < repetitions; ++r) {
    const auto start = std::chrono::steady_clock::now();
    f();
    best = std::min(best, std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
  }
  return best;
}

//! The optimized path must be at least minimum_speedup times faster than the reference.
//! The thresholds keep a conservative share of the advantage expected from operation counts.
void check_speed(std::string_view what, double reference, double optimized, double minimum_speedup) {
  const double speedup = reference / optimized;
  std::println("{:<48} reference {:9.4f} s, optimized {:9.4f} s, speed-up {:6.2f} (required {:.2f})",
               what,
               reference,
               optimized,
               speedup,
               minimum_speedup);
  if (not(speedup >= minimum_speedup))
    throw std::runtime_error(
        std::format("{}: speed-up {:.2f} is below the required {:.2f}", what, speedup, minimum_speedup));
}

void test_speed() {
  Random uniform;
  Matrix sink;
  Vector vector_sink;

  {
    // Densifying a sparse block for an addition against adding its stored entries.
    const Index n = 2000;
    Vector      variance(n);
    for (auto& value : variance) value = 1.5 + uniform();
    CovarianceMatrix S;
    S.add_correlation(Block(Range(0, n), Range(0, n), {0, 0}, std::make_shared<Sparse>(Sparse::diagonal(variance))));
    Matrix     A(n, n, 0.0);
    const auto ref = best_seconds([&] { StridedMatrixView{A} += static_cast<const Matrix>(Sparse::diagonal(variance)); });
    const auto opt = best_seconds([&] { StridedMatrixView{A} += S; });
    check_speed("Sparse diagonal covariance addition (n = 2000)", ref, opt, 10.0);
  }
  // The explicit-inverse state gain, used by every method before, against the cheaper of the
  // Cholesky state form and the measurement form. For m >> n both state forms are dominated by
  // 2 n^2 m operations (a matrix product before, triangular solves now), so that case only
  // guards against choosing the measurement form, which is an order of magnitude slower there.
  for (const auto& [n, m, minimum] : {std::tuple<Index, Index, double>{600, 600, 1.3},
                                      std::tuple<Index, Index, double>{300, 1500, 0.8},
                                      std::tuple<Index, Index, double>{800, 100, 4.0}}) {
    const auto K   = random_matrix(m, n, uniform);
    const auto Sa  = covariance(n, 0.25, 0.0, true, uniform);
    const auto Se  = covariance(m, 0.01, 0.0, false, uniform);
    const auto ref = best_seconds([&] { sink = reference_state_gain(K, *Se, *Sa); });
    const auto opt = best_seconds([&] { sink = oem::gain(K, *Se, *Sa); });
    check_speed(std::format("Gain (n = {}, m = {})", n, m), ref, opt, minimum);
  }
  {
    // One direct Gauss-Newton step: general product and LU against symmetric update and Cholesky.
    const Index                     n = 600, m = 1200;
    const auto                      K  = random_matrix(m, n, uniform);
    const auto                      Sa = covariance(n, 0.25, 0.0, true, uniform);
    const auto                      Se = covariance(m, 0.01, 0.0, false, uniform);
    const Vector                    b  = random_vector(n, uniform);
    const oem::LinearSolverSettings direct{};
    const auto ref = best_seconds([&] { vector_sink = lu_solve(reference_hessian(K, *Se, *Sa), b); });
    const auto opt = best_seconds([&] {
      oem::StateSystem system(K, *Se, *Sa, nullptr, direct);
      vector_sink = system.solve(b, 0.0);
    });
    check_speed("Direct state step (n = 600, m = 1200)", ref, opt, 1.15);
  }
  {
    // Five LM trials of one step: re-forming H for every trial against forming it once.
    const Index                     n = 400, m = 1200, trials = 5;
    const auto                      K  = random_matrix(m, n, uniform);
    const auto                      Sa = covariance(n, 0.25, 0.0, true, uniform);
    const auto                      Se = covariance(m, 0.01, 0.0, false, uniform);
    const CovarianceMatrix          D  = damping_of(*Sa);
    const Matrix                    D_dense = D.get_inverse();
    const Vector                    b       = random_vector(n, uniform);
    const oem::LinearSolverSettings direct{};
    const auto                      ref = best_seconds([&] {
      for (Index t = 0; t < trials; ++t) {
        Matrix A  = D_dense;
        A        *= static_cast<Numeric>(t + 1);
        A        += reference_hessian(K, *Se, *Sa);
        vector_sink = lu_solve(A, b);
      }
    });
    const auto                      opt = best_seconds([&] {
      oem::StateSystem system(K, *Se, *Sa, &D, direct);
      for (Index t = 0; t < trials; ++t) vector_sink = system.solve(b, static_cast<Numeric>(t + 1));
    });
    check_speed("Five damped LM trials (n = 400, m = 1200)", ref, opt, 2.0);
  }
  {
    // Measurement-space step: LU against Cholesky of the m-by-m system.
    const Index                     n = 100, m = 1500;
    const auto                      K  = random_matrix(m, n, uniform);
    const auto                      Sa = covariance(n, 0.25, 0.0, true, uniform);
    const auto                      Se = covariance(m, 0.01, 0.0, false, uniform);
    const Vector                    u  = random_vector(m, uniform);
    const oem::LinearSolverSettings direct{};
    const auto ref = best_seconds([&] { vector_sink = lu_solve(reference_measurement_matrix(K, *Se, *Sa), u); });
    const auto opt = best_seconds([&] {
      oem::MeasurementSystem system(K, *Se, *Sa, direct);
      vector_sink = system.solve(u, 0.0);
    });
    check_speed("Direct measurement step (n = 100, m = 1500)", ref, opt, 1.1);
  }
  require(sink.size() > 0 and vector_sink.size() > 0, "Timed results were not kept");
}
}  // namespace

int main(int argc, char** argv) try {
  require(argc == 2, "Usage: test_oem_solver accuracy|speed");
  const std::string_view mode{argv[1]};
  if (mode == "accuracy")
    test_accuracy();
  else if (mode == "speed")
    test_speed();
  else
    require(false, "Unknown test mode");
  return EXIT_SUCCESS;
} catch (const std::exception& error) {
  std::println(stderr, "OEM solver regression ({}): {}", argc > 1 ? argv[1] : "", error.what());
  return EXIT_FAILURE;
}
