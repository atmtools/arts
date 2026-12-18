/** The Sparse mult overloads and transpose_mult, y = alpha M x + beta y and A = alpha B C + beta A, against dense
 *
 * The dense mult of the same matrix, as a Matrix, is BLAS, so it is the reference.  The operands are strided and
 * transposed views.  With beta zero, the output starts as NaN in the sparse case, as it must only be written.
 *
 * Also insert_elements, against the dense sum of the elements in their order.
 */

#include <matpack.h>
#include <matpack_sparse.h>

#include <array>
#include <cmath>
#include <limits>
#include <print>
#include <random>

namespace {
std::mt19937_64 rng(42);

Numeric rnd() { return std::uniform_real_distribution<Numeric>(-1.0, 1.0)(rng); }

Sparse random_sparse(Index nr, Index nc, Numeric fill) {
  Sparse S(nr, nc);
  for (Index r = 0; r < nr; r++) {
    for (Index c = 0; c < nc; c++) {
      if (std::uniform_real_distribution<Numeric>(0.0, 1.0)(rng) < fill) S.rw(r, c) = rnd();
    }
  }
  return S;
}

Matrix random_matrix(Index nr, Index nc) {
  Matrix A(nr, nc);
  for (auto& x : A.view_as(A.size())) x = rnd();
  return A;
}

Vector random_vector(Index n) {
  Vector x(n);
  for (auto& v : x) v = rnd();
  return x;
}

constexpr Numeric NaN = std::numeric_limits<Numeric>::quiet_NaN();

int failures = 0;

//! The largest difference relative to the largest reference value must be at the level of the summation order
void check(const auto& got, const auto& expected, const char* what, Numeric alpha, Numeric beta) {
  Numeric scale = 0.0, diff = 0.0;
  for (Size i = 0; i < got.size(); i++) {
    scale = std::max(scale, std::abs(expected.elem_at(i)));
    diff  = std::max(diff, std::abs(got.elem_at(i) - expected.elem_at(i)));
  }
  if (not(diff <= 1e-14 * scale)) {
    std::println(stderr, "{} with alpha {} and beta {}: largest difference {} of {}", what, alpha, beta, diff, scale);
    failures++;
  }
}
}  // namespace

int main() {
  constexpr std::array<std::pair<Numeric, Numeric>, 5> factors{
      {{1.0, 0.0}, {2.5, 0.0}, {1.0, 1.0}, {-0.5, 0.75}, {1.0, -2.0}}};

  const Sparse S  = random_sparse(37, 23, 0.2);
  const Matrix Sd = static_cast<Matrix>(S);

  for (const auto& [alpha, beta] : factors) {
    // y = alpha S x + beta y, every second element of x and every third of y
    {
      const Vector x_data = random_vector(2 * 23);
      const Vector y0     = random_vector(3 * 37);
      Vector       y_ref = y0, y = y0;
      if (beta == 0.0) {
        y_ref = 0.0;
        y     = NaN;
      }
      const auto x = x_data[StridedRange(0, 23, 2)];
      mult(y_ref[StridedRange(0, 37, 3)], Sd, x, alpha, beta);
      mult(y[StridedRange(0, 37, 3)], S, x, alpha, beta);
      check(y[StridedRange(0, 37, 3)], y_ref[StridedRange(0, 37, 3)], "y = S x", alpha, beta);
    }

    // y = alpha S^T x + beta y, every third element of x and every second of y
    {
      const Vector x_data = random_vector(3 * 37);
      const Vector y0     = random_vector(2 * 23);
      Vector       y_ref = y0, y = y0;
      if (beta == 0.0) {
        y_ref = 0.0;
        y     = NaN;
      }
      const auto x = x_data[StridedRange(0, 37, 3)];
      mult(y_ref[StridedRange(0, 23, 2)], transpose(Sd), x, alpha, beta);
      transpose_mult(y[StridedRange(0, 23, 2)], S, x, alpha, beta);
      check(y[StridedRange(0, 23, 2)], y_ref[StridedRange(0, 23, 2)], "y = S^T x", alpha, beta);
    }

    // A = alpha S C + beta A, C every second column, A a transposed view
    {
      const Matrix C_data = random_matrix(23, 2 * 11);
      const Matrix A0     = random_matrix(11, 37);
      Matrix       A_ref = A0, A = A0;
      if (beta == 0.0) {
        A_ref = 0.0;
        A     = NaN;
      }
      const auto C = C_data[joker, StridedRange(0, 11, 2)];
      mult(transpose(A_ref), Sd, C, alpha, beta);
      mult(transpose(A), S, C, alpha, beta);
      check(A, A_ref, "A = S C", alpha, beta);
    }

    // A = alpha B S + beta A, B every second row, A every second row of a larger matrix
    {
      const Matrix B_data = random_matrix(2 * 13, 37);
      const Matrix A0     = random_matrix(2 * 13, 23);
      Matrix       A_ref = A0, A = A0;
      if (beta == 0.0) {
        A_ref = 0.0;
        A     = NaN;
      }
      const auto B = B_data[StridedRange(0, 13, 2), joker];
      mult(A_ref[StridedRange(0, 13, 2), joker], B, Sd, alpha, beta);
      mult(A[StridedRange(0, 13, 2), joker], B, S, alpha, beta);
      check(A[StridedRange(0, 13, 2), joker], A_ref[StridedRange(0, 13, 2), joker], "A = B S", alpha, beta);
    }
  }

  // insert_elements replaces the elements by the given ones, in unsorted order with duplicates, which are summed
  {
    constexpr Index nr = 29, nc = 17, n = 400;
    ArrayOfIndex    rows(n), cols(n);
    Vector          values(n);
    Matrix          expected(nr, nc, 0.0);
    for (Index i = 0; i < n; i++) {
      rows[i]                     = std::uniform_int_distribution<Index>(0, nr - 1)(rng);
      cols[i]                     = std::uniform_int_distribution<Index>(0, nc - 1)(rng);
      values[i]                   = rnd();
      expected[rows[i], cols[i]] += values[i];
    }

    Sparse S_in = random_sparse(nr, nc, 0.5);
    S_in.insert_elements(n, rows, cols, values);

    const auto starts  = S_in.row_starts();
    const auto columns = S_in.column_indices();
    bool       sorted  = true;
    for (Index r = 0; r < nr; r++)
      for (int k = starts[r] + 1; k < starts[r + 1]; k++) sorted = sorted and columns[k - 1] < columns[k];

    if (not sorted or static_cast<Matrix>(S_in) != expected) {
      std::println(stderr,
                   "insert_elements: ascending unique columns {}, same values as the dense sum {}",
                   sorted,
                   static_cast<Matrix>(S_in) == expected);
      failures++;
    }
  }

  if (failures == 0) std::println("All Sparse mult checks passed");
  return failures == 0 ? 0 : 1;
}
