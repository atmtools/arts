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
  if (iy.size() != freqs.size() or static_cast<Size>(diy.nrows()) != freqs.size())
    arts::user_error(R"(Mismatch in size of spectral radiance, spectral radiance jacobian, and frequency grid

freq_grid.size() = {}
iy.size()        = {}
diy.shape()      = {:B} [row count must match frequency grid size]
)",
                     freqs.size(),
                     iy.size(),
                     diy.shape());

  for (Size j = 0; j < freqs.size(); j++) {
    const Numeric df  = invrayjean(1.0, freqs[j]);
    iy[j]            *= df;
    diy[j]           *= df;
  }
}

void apply_planck(StokvecVector& iy, StokvecMatrix& diy, const AscendingGrid& freqs, const PropagationPathPoint&) {
  if (iy.size() != freqs.size() or static_cast<Size>(diy.nrows()) != freqs.size())
    arts::user_error(R"(Mismatch in size of spectral radiance, spectral radiance jacobian, and frequency grid

freq_grid.size() = {}
iy.size()        = {}
diy.shape()      = {:B} [row count must match frequency grid size]
)",
                     freqs.size(),
                     iy.size(),
                     diy.shape());

  for (Size j = 0; j < freqs.size(); j++) {
    auto&  v = iy[j];
    auto&& f = freqs[j];

    // The polarized components are F((I + x) / 2) - F((I - x) / 2), for x = Q, U, V,
    // so their derivatives are dx (F'_+ + F'_-) / 2 + dI (F'_+ - F'_-) / 2
    const auto pol_factors = [&](const Numeric x) {
      const Numeric dplus  = dinvplanckdI(0.5 * (v.I() + x), f);
      const Numeric dminus = dinvplanckdI(0.5 * (v.I() - x), f);
      return std::pair{0.5 * (dplus + dminus), 0.5 * (dplus - dminus)};
    };

    const Numeric dI         = dinvplanckdI(v.I(), f);
    const auto [dQ, dQ_by_I] = pol_factors(v.Q());
    const auto [dU, dU_by_I] = pol_factors(v.U());
    const auto [dV, dV_by_I] = pol_factors(v.V());

    const Stokvec normal{invplanck(v.I(), f),
                         invplanck(0.5 * (v.I() + v.Q()), f) - invplanck(0.5 * (v.I() - v.Q()), f),
                         invplanck(0.5 * (v.I() + v.U()), f) - invplanck(0.5 * (v.I() - v.U()), f),
                         invplanck(0.5 * (v.I() + v.V()), f) - invplanck(0.5 * (v.I() - v.V()), f)};

    v = normal;
    for (auto& d : diy[j]) {
      d = Stokvec{dI * d.I(), dQ * d.Q() + dQ_by_I * d.I(), dU * d.U() + dU_by_I * d.I(), dV * d.V() + dV_by_I * d.I()};
    }
  }
}

void apply_W_m2_m_sr(StokvecVector&              iy,
                     StokvecMatrix&              diy,
                     const AscendingGrid&        freqs,
                     const PropagationPathPoint& point) {
  if (iy.size() != freqs.size() or static_cast<Size>(diy.nrows()) != freqs.size())
    arts::user_error(R"(Mismatch in size of spectral radiance, spectral radiance jacobian, and frequency grid

freq_grid.size() = {}
iy.size()        = {}
diy.shape()      = {:B} [row count must match frequency grid size]
)",
                     freqs.size(),
                     iy.size(),
                     diy.shape());

  for (Size j = 0; j < freqs.size(); j++) {
    const Numeric df  = (freqs[j] * (freqs[j] / Constant::c));
    diy[j]           *= df * Math::pow2(point.nreal);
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
