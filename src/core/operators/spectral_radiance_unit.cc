#include "spectral_radiance_unit.h"

#include <arts_constexpr_math.h>
#include <debug.h>
#include <physics_funcs.h>

#include <utility>

namespace {
void apply_unit(StokvecVector& iy, StokvecMatrix& diy, const AscendingGrid&, const PropagationPathPoint& point) {
  if (point.nreal != 1.0) {
    diy *= Math::pow2(point.nreal);
    iy  *= Math::pow2(point.nreal);
  }
}

void apply_rjbt(StokvecVector& iy, StokvecMatrix& diy, const AscendingGrid& freqs, const PropagationPathPoint&) {
  if (iy.size() != freqs.size() or static_cast<Size>(diy.ncols()) != freqs.size())
    arts::user_error(R"(Mismatch in size of spectral radiance, spectral radiance jacobian, and frequency grid

freq_grid.size() = {}
iy.size()        = {}
diy.shape()      = {:B} [column size must match frequency grid size]
)",
                     freqs.size(),
                     iy.size(),
                     diy.shape());

  for (Size j = 0; j < freqs.size(); j++) {
    const Numeric df  = invrayjean(1.0, freqs[j]);
    iy[j]            *= df;
    diy[joker, j]    *= df;
  }
}

void apply_planck(StokvecVector& iy, StokvecMatrix& diy, const AscendingGrid& freqs, const PropagationPathPoint&) {
  if (iy.size() != freqs.size() or static_cast<Size>(diy.ncols()) != freqs.size())
    arts::user_error(R"(Mismatch in size of spectral radiance, spectral radiance jacobian, and frequency grid

freq_grid.size() = {}
iy.size()        = {}
diy.shape()      = {:B} [column size must match frequency grid size]
)",
                     freqs.size(),
                     iy.size(),
                     diy.shape());

  for (Size j = 0; j < freqs.size(); j++) {
    auto&         v = iy[j];
    auto&&        f = freqs[j];
    const Stokvec deriv{dinvplanckdI(v.I(), f),
                        dinvplanckdI(0.5 * (v.I() + v.Q()), f) - dinvplanckdI(0.5 * (v.I() - v.Q()), f),
                        dinvplanckdI(0.5 * (v.I() + v.U()), f) - dinvplanckdI(0.5 * (v.I() - v.U()), f),
                        dinvplanckdI(0.5 * (v.I() + v.V()), f) - dinvplanckdI(0.5 * (v.I() - v.V()), f)};
    const Stokvec normal{invplanck(v.I(), f),
                         invplanck(0.5 * (v.I() + v.Q()), f) - invplanck(0.5 * (v.I() - v.Q()), f),
                         invplanck(0.5 * (v.I() + v.U()), f) - invplanck(0.5 * (v.I() - v.U()), f),
                         invplanck(0.5 * (v.I() + v.V()), f) - invplanck(0.5 * (v.I() - v.V()), f)};

    v = normal;
    for (Index i = 0; i < diy.nrows(); i++) diy[i, j] *= deriv;
  }
}

void apply_W_m2_m_sr(StokvecVector&              iy,
                     StokvecMatrix&              diy,
                     const AscendingGrid&        freqs,
                     const PropagationPathPoint& point) {
  if (iy.size() != freqs.size() or static_cast<Size>(diy.ncols()) != freqs.size())
    arts::user_error(R"(Mismatch in size of spectral radiance, spectral radiance jacobian, and frequency grid

freq_grid.size() = {}
iy.size()        = {}
diy.shape()      = {:B} [column size must match frequency grid size]
)",
                     freqs.size(),
                     iy.size(),
                     diy.shape());

  for (Size j = 0; j < freqs.size(); j++) {
    const Numeric df  = (freqs[j] * (freqs[j] / Constant::c));
    diy[joker, j]    *= df * Math::pow2(point.nreal);
    iy[j]            *= df * Math::pow2(point.nreal);
  }
}

void apply_W_m2_m1_sr(StokvecVector& iy, StokvecMatrix& diy, const AscendingGrid&, const PropagationPathPoint& point) {
  diy *= Math::pow2(point.nreal) * Constant::c;
  iy  *= Math::pow2(point.nreal) * Constant::c;
}
}  // namespace

void apply_spectral_radiance_unit(StokvecVector&              spectral_rad,
                                  StokvecMatrix&              spectral_rad_jac,
                                  const AscendingGrid&        freq_grid,
                                  const PropagationPathPoint& ray_point,
                                  SpectralRadianceUnitType    unit) {
  switch (unit) {
    case SpectralRadianceUnitType::unit:     return apply_unit(spectral_rad, spectral_rad_jac, freq_grid, ray_point);
    case SpectralRadianceUnitType::RJBT:     return apply_rjbt(spectral_rad, spectral_rad_jac, freq_grid, ray_point);
    case SpectralRadianceUnitType::PlanckBT: return apply_planck(spectral_rad, spectral_rad_jac, freq_grid, ray_point);
    case SpectralRadianceUnitType::W_m2_m_sr:
      return apply_W_m2_m_sr(spectral_rad, spectral_rad_jac, freq_grid, ray_point);
    case SpectralRadianceUnitType::W_m2_m1_sr:
      return apply_W_m2_m1_sr(spectral_rad, spectral_rad_jac, freq_grid, ray_point);
  }

  arts::user_error("Unsupported SpectralRadianceUnitType: {}", unit);
  std::unreachable();
}
