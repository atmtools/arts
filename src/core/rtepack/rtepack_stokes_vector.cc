#include "rtepack_stokes_vector.h"

#include <physics_funcs.h>

#include <cassert>
#include <utility>

namespace rtepack {
std::function<stokvec(const stokvec, const Numeric)> unit_converter(const SpectralRadianceUnitType type,
                                                                    const Numeric                  n) {
  using enum SpectralRadianceUnitType;
  switch (type) {
    case unit: return [n2 = n * n](const stokvec v, const Numeric) { return n2 * v; };
    case RJBT: return [](const stokvec v, const Numeric f) { return invrayjean(1.0, f) * v; };
    case PlanckBT:
      return [](const stokvec v, const Numeric f) {
        return stokvec{invplanck(v.I(), f),
                       invplanck(0.5 * (v.I() + v.Q()), f) - invplanck(0.5 * (v.I() - v.Q()), f),
                       invplanck(0.5 * (v.I() + v.U()), f) - invplanck(0.5 * (v.I() - v.U()), f),
                       invplanck(0.5 * (v.I() + v.V()), f) - invplanck(0.5 * (v.I() - v.V()), f)};
      };
    case SpectralRadianceUnitType::W_m2_m_sr:
      return [n2 = n * n](const stokvec v, const Numeric f) { return n2 * v * (f * (f / Constant::c)); };
    case SpectralRadianceUnitType::W_m2_m1_sr:
      return [n2 = n * n](const stokvec v, const Numeric) { return n2 * v * Constant::c; };
  }

  std::unreachable();
}

std::function<stokvec(const stokvec, const stokvec, const Numeric)> dunit_converter(const SpectralRadianceUnitType type,
                                                                                    const Numeric                  n) {
  using enum SpectralRadianceUnitType;
  switch (type) {
    case unit: return [n2 = n * n](const stokvec dv, const stokvec, const Numeric) { return n2 * dv; };
    case RJBT: return [](const stokvec dv, const stokvec, const Numeric f) { return invrayjean(1.0, f) * dv; };
    case PlanckBT:
      return [](const stokvec dv, const stokvec v, const Numeric f) {
        // The polarized components are F((I + x) / 2) - F((I - x) / 2), for x = Q, U, V
        const auto dpol = [&](const Numeric x, const Numeric dx) {
          const Numeric dplus  = dinvplanckdI(0.5 * (v.I() + x), f);
          const Numeric dminus = dinvplanckdI(0.5 * (v.I() - x), f);
          return 0.5 * ((dplus + dminus) * dx + (dplus - dminus) * dv.I());
        };

        return stokvec{dinvplanckdI(v.I(), f) * dv.I(), dpol(v.Q(), dv.Q()), dpol(v.U(), dv.U()), dpol(v.V(), dv.V())};
      };
    case SpectralRadianceUnitType::W_m2_m_sr:
      return
          [n2 = n * n](const stokvec dv, const stokvec, const Numeric f) { return n2 * dv * (f * (f / Constant::c)); };
    case SpectralRadianceUnitType::W_m2_m1_sr:
      return [n2 = n * n](const stokvec dv, const stokvec, const Numeric) { return n2 * dv * Constant::c; };
  }

  std::unreachable();
}

void mult(stokvec_vector_view y, const Sparse &A, const stokvec_vector_const_view &x, Numeric alpha, Numeric beta) {
  assert(static_cast<Index>(y.size()) == A.nrows());
  assert(static_cast<Index>(x.size()) == A.ncols());

  const Index nr     = A.nrows();
  const auto  starts = A.row_starts();
  const auto  cols   = A.column_indices();
  const auto  vals   = A.values();

  //! The sum of each row into y by update, chosen once, as the scaling costs as much as a sparse row
  const auto rows = [&](auto &&update) {
    for (Index r = 0; r < nr; r++) {
      stokvec sum{0.0, 0.0, 0.0, 0.0};
      for (int k = starts[r]; k < starts[r + 1]; k++) sum = fma(vals[k], x[cols[k]], sum);
      update(y[r], sum);
    }
  };

  if (alpha == 1.0 and beta == 1.0) {
    rows([](stokvec &yr, const stokvec &sum) { yr += sum; });
  } else if (beta == 0.0) {
    rows([alpha](stokvec &yr, const stokvec &sum) { yr = alpha * sum; });
  } else {
    rows([alpha, beta](stokvec &yr, const stokvec &sum) { yr = alpha * sum + beta * yr; });
  }
}
}  // namespace rtepack
