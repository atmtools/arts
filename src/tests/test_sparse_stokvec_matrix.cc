//! The runs of SparseStokvecMatrix against a dense StokvecMatrix that is given the same weights

#include <obsel.h>

#include <algorithm>
#include <cmath>
#include <random>
#include <stdexcept>
#include <string_view>

namespace {
//! A weight with all components nonzero, so that no weight is skipped as zero
Stokvec random_weight(std::mt19937_64& rng) {
  std::uniform_real_distribution<Numeric> u(0.5, 1.5);
  return {u(rng), -u(rng), u(rng), -u(rng)};
}

//! The sparse and the dense matrix hold the same weights, and the runs are sorted, contiguous and as long as can be
void assert_same(const sensor::SparseStokvecMatrix& w, const StokvecMatrix& dense, std::string_view name) {
  if (w.shape() != dense.shape()) throw std::runtime_error(arts::format("{}: the shapes differ", name));

  for (Size i = 0; i < static_cast<Size>(dense.nrows()); i++) {
    for (Size j = 0; j < static_cast<Size>(dense.ncols()); j++) {
      if (w[i, j] != dense[i, j])
        throw std::runtime_error(
            arts::format("{}: weight [{}, {}] is {:B,}, not {:B,}", name, i, j, w[i, j], dense[i, j]));
    }
  }

  if (StokvecMatrix(w) != dense) throw std::runtime_error(arts::format("{}: the dense copy differs", name));

  //! The weights read from the dense matrix in order of row and then column are the same runs
  if (w != sensor::SparseStokvecMatrix(dense))
    throw std::runtime_error(arts::format("{}: the runs are not those of the dense matrix", name));

  Size next = 0;
  for (Size k = 0; k < w.runs().size(); k++) {
    const auto& r = w.runs()[k];
    if (r.n == 0 or r.start != next)
      throw std::runtime_error(arts::format("{}: run {} is not after the one before", name, k));
    if (k > 0) {
      const auto& p = w.runs()[k - 1];
      if (p.ip > r.ip or (p.ip == r.ip and p.f0 + p.n >= r.f0))
        throw std::runtime_error(arts::format("{}: run {} is not sorted after, or touches, the one before", name, k));
    }
    next += r.n;
  }
  if (next != w.size()) throw std::runtime_error(arts::format("{}: the runs do not hold all values", name));
}

void test_random_inserts() {
  constexpr Size nrows = 5, ncols = 9;

  std::mt19937_64                     rng(42);
  std::uniform_int_distribution<Size> row(0, nrows - 1), col(0, ncols - 1);

  //! Inserted in random order, so weights are put before, between, after and inside runs, joining runs
  for (Size trial = 0; trial < 20; trial++) {
    sensor::SparseStokvecMatrix w(nrows, ncols);
    StokvecMatrix               dense(nrows, ncols, Stokvec{0.0, 0.0, 0.0, 0.0});

    for (Size k = 0; k < 40; k++) {
      const Size    i = row(rng), j = col(rng);
      const Stokvec v = random_weight(rng);
      w[i, j]         = v;
      dense[i, j]     = v;
      assert_same(w, dense, arts::format("trial {}, insert {} at [{}, {}]", trial, k, i, j));
    }
  }

  //! Every weight of a full row, from the outside in, joins two runs at last
  sensor::SparseStokvecMatrix w(1, ncols);
  StokvecMatrix               dense(1, ncols, Stokvec{0.0, 0.0, 0.0, 0.0});
  for (Size k = 0; k < ncols; k++) {
    const Size j = k % 2 == 0 ? k / 2 : ncols - 1 - k / 2;
    w[0, j] = dense[0, j] = random_weight(rng);
    assert_same(w, dense, arts::format("outside in, column {}", j));
  }
  if (w.runs().size() != 1) throw std::runtime_error("A full row must be one run");
}

void test_embed() {
  std::mt19937_64             rng(7);
  sensor::SparseStokvecMatrix w(3, 6);
  StokvecMatrix               dense(3, 6, Stokvec{0.0, 0.0, 0.0, 0.0});
  for (const auto& [i, j] :
       std::array<std::pair<Size, Size>, 9>{{{0, 0}, {0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 0}, {2, 4}, {2, 5}}})
    w[i, j] = dense[i, j] = random_weight(rng);

  //! Columns 1 and 2 become 2 and 4, so the runs over them split; the others stay contiguous
  const std::array<Size, 6> col_map{0, 2, 4, 5, 6, 7};
  constexpr Size            row_offset = 2;

  StokvecMatrix expected(6, 9, Stokvec{0.0, 0.0, 0.0, 0.0});
  for (Size i = 0; i < 3; i++) {
    for (Size j = 0; j < 6; j++) expected[i + row_offset, col_map[j]] = dense[i, j];
  }

  assert_same(sensor::embed(w, 6, 9, row_offset, col_map), expected, "embed");
  assert_same(sensor::embed(sensor::SparseStokvecMatrix{w}, 6, 9, row_offset, col_map), expected, "embed, moved");
}

void test_sumup() {
  constexpr Size nrows = 4, ncols = 7, nx = 3;

  std::mt19937_64                     rng(3);
  std::uniform_int_distribution<Size> row(0, nrows - 1), col(0, ncols - 1);

  sensor::SparseStokvecMatrix w(nrows, ncols);
  StokvecMatrix               dense(nrows, ncols, Stokvec{0.0, 0.0, 0.0, 0.0});
  for (Size k = 0; k < 15; k++) {
    const Size i = row(rng), j = col(rng);
    w[i, j] = dense[i, j] = random_weight(rng);
  }

  StokvecVector rad(ncols);
  StokvecMatrix jac(ncols, nx);
  for (auto& s : rad) s = random_weight(rng);
  for (Size f = 0; f < ncols; f++) {
    for (Size x = 0; x < nx; x++) jac[f, x] = random_weight(rng);
  }

  for (Size ip = 0; ip < nrows; ip++) {
    //! The dense sums over every frequency of the geometry
    Numeric y = 0.0;
    Vector  dy(nx, 0.0);
    for (Size f = 0; f < ncols; f++) {
      y += dot(dense[ip, f], rad[f]);
      for (Size x = 0; x < nx; x++) dy[x] += dot(dense[ip, f], jac[f, x]);
    }

    const auto check = [ip](Numeric got, Numeric want, std::string_view what) {
      if (std::abs(got - want) > 1e-14 * std::abs(want))
        throw std::runtime_error(arts::format("Geometry {}: {} is {}, not {}", ip, what, got, want));
    };

    check(sensor::sumup(w, rad, ip), y, "the sum");

    Vector out(nx, 0.0), atomic_out(nx, 0.0);
    sensor::sumup(out, w, jac, ip);
    sensor::atomic_sumup(atomic_out, sensor::geometry_weights(w, ip), jac);
    for (Size x = 0; x < nx; x++) {
      check(out[x], dy[x], "the Jacobian sum");
      check(atomic_out[x], dy[x], "the atomic Jacobian sum");
    }
  }
}
}  // namespace

int main() try {
  test_random_inserts();
  test_embed();
  test_sumup();
  return EXIT_SUCCESS;
} catch (const std::exception& e) {
  arts::println(stderr, "Test failed:\n{}", e.what());
  return EXIT_FAILURE;
}
