/** rtepack::mult of a Sparse and a Stokes vector, y = alpha A x + beta y, against matpack
 *
 * The reference is matpack's Sparse times Vector, which is Eigen, once per Stokes component on strided views of the
 * same data.  With beta zero, the output starts as NaN, as it must only be written.  A has empty rows.
 */

#include <rtepack.h>

#include <cmath>
#include <limits>
#include <print>
#include <random>

namespace {
std::mt19937_64 rng(42);

Numeric rnd() { return std::uniform_real_distribution<Numeric>(-1.0, 1.0)(rng); }

int failures = 0;

void run(Index nr, Index nc, Numeric fill, Numeric alpha, Numeric beta) {
  Sparse A(nr, nc);
  for (Index r = 1; r < nr; r += 2) {
    for (Index c = 0; c < nc; c++) {
      if (std::uniform_real_distribution<Numeric>(0.0, 1.0)(rng) < fill) A.rw(r, c) = rnd();
    }
  }

  StokvecVector x(nc), y0(nr);
  for (auto& v : x) v = {rnd(), rnd(), rnd(), rnd()};
  for (auto& v : y0) v = {rnd(), rnd(), rnd(), rnd()};

  StokvecVector got = y0;
  if (beta == 0.0) got = Stokvec{std::numeric_limits<Numeric>::quiet_NaN()};
  mult(got, A, x, alpha, beta);

  StokvecVector expected = y0;
  for (Index s = 0; s < 4; s++) {
    mult(rtepack::elements(expected)[joker, s], A, rtepack::elements(x)[joker, s], alpha, beta);
  }

  Numeric scale = 0.0, diff = 0.0;
  for (Index r = 0; r < nr; r++) {
    for (Index s = 0; s < 4; s++) {
      scale = std::max(scale, std::abs(expected[r][s]));
      diff  = std::max(diff, std::abs(got[r][s] - expected[r][s]));
    }
  }
  if (not(diff <= 1e-14 * scale)) {
    std::println(stderr,
                 "{} x {} with fill {}, alpha {} and beta {}: largest difference {} of {}",
                 nr,
                 nc,
                 fill,
                 alpha,
                 beta,
                 diff,
                 scale);
    failures++;
  }
}
}  // namespace

int main() {
  for (const auto& [nr, nc, fill] : {std::tuple<Index, Index, Numeric>{23, 31, 0.2},
                                     std::tuple<Index, Index, Numeric>{40, 7, 0.6},
                                     std::tuple<Index, Index, Numeric>{1, 1, 1.0}}) {
    for (const auto& [alpha, beta] :
         {std::pair{1.0, 0.0}, std::pair{1.0, 1.0}, std::pair{0.7, -1.3}, std::pair{-2.0, 0.0}}) {
      run(nr, nc, fill, alpha, beta);
    }
  }

  if (failures != 0) {
    std::println(stderr, "{} failures", failures);
    return 1;
  }
}
