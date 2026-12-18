#include <debug.h>
#include <path_point.h>
#include <physics_funcs.h>
#include <rtepack.h>
#include <sun.h>
#include <surf.h>
#include <workspace.h>

#include <algorithm>

void spectral_rad_bkgAgendasAtEndOfPath(const Workspace&            ws,
                                        StokvecVector&              spectral_rad_bkg,
                                        StokvecMatrix&              spectral_rad_bkg_jac,
                                        const AscendingGrid&        freq_grid,
                                        const JacobianTargets&      jac_targets,
                                        const PropagationPathPoint& ray_point,
                                        const SurfaceField&         surf_field,
                                        const SubsurfaceField&      subsurf_field,
                                        const Agenda&               spectral_rad_space_agenda,
                                        const Agenda&               spectral_rad_surface_agenda) try {
  ARTS_TIME_REPORT

  using enum PathPositionType;
  switch (ray_point.los_type) {
    case atm:     arts::user_error("Undefined what to do with an atmospheric background"); break;
    case unknown: arts::user_error("Undefined background type"); break;
    case space:
      spectral_rad_space_agendaExecute(
          ws, spectral_rad_bkg, spectral_rad_bkg_jac, freq_grid, jac_targets, ray_point, spectral_rad_space_agenda);
      break;
    case surface:
      spectral_rad_surface_agendaExecute(ws,
                                         spectral_rad_bkg,
                                         spectral_rad_bkg_jac,
                                         freq_grid,
                                         jac_targets,
                                         ray_point,
                                         surf_field,
                                         subsurf_field,
                                         spectral_rad_surface_agenda);
      break;
  }
}
ARTS_METHOD_ERROR_CATCH

namespace {
StokvecVector from_temp(const ConstVectorView& freq_grid, const Numeric t) {
  StokvecVector v(freq_grid.size(), Stokvec{0.0});
  std::transform(freq_grid.begin(), freq_grid.end(), v.begin(), [t](auto f) { return Stokvec{planck(f, t)}; });
  return v;
}
}  // namespace

void spectral_radUniformCosmicBackground(StokvecVector& spectral_rad, const AscendingGrid& freq_grid) {
  ARTS_TIME_REPORT

  constexpr auto t = Constant::cosmic_microwave_background_temperature;
  spectral_rad     = from_temp(freq_grid, t);
}

void spectral_radSunOrCosmicBackground(StokvecVector&                     spectral_rad,
                                       const AscendingGrid&               freq_grid,
                                       const ArrayOfPropagationPathPoint& sun_path,
                                       const Sun&                         sun,
                                       const SurfaceField&                surf_field) try {
  ARTS_TIME_REPORT

  spectral_rad.resize(freq_grid.size());

  if (set_spectral_rad_if_sun_intersection(spectral_rad, sun, sun_path.back(), surf_field)) return;

  spectral_radUniformCosmicBackground(spectral_rad, freq_grid);
}
ARTS_METHOD_ERROR_CATCH

void spectral_radSunsOrCosmicBackground(StokvecVector&              spectral_rad,
                                        const AscendingGrid&        freq_grid,
                                        const PropagationPathPoint& ray_point,
                                        const ArrayOfSun&           suns,
                                        const SurfaceField&         surf_field) {
  ARTS_TIME_REPORT

  spectral_rad.resize(freq_grid.size());

  for (auto& sun : suns) {
    if (set_spectral_rad_if_sun_intersection(spectral_rad, sun, ray_point, surf_field)) { return; }
  }

  spectral_radUniformCosmicBackground(spectral_rad, freq_grid);
}

void spectral_radSurfaceBlackbody(StokvecVector&              spectral_rad,
                                  StokvecMatrix&              spectral_rad_jac,
                                  const AscendingGrid&        freq_grid,
                                  const SurfaceField&         surf_field,
                                  const JacobianTargets&      jac_targets,
                                  const PropagationPathPoint& ray_point) {
  ARTS_TIME_REPORT

  constexpr auto key = SurfaceKey::t;

  if (not surf_field.contains(key)) arts::user_error("Surface field does not contain temperature");

  const Numeric lat = ray_point.pos[1], lon = ray_point.pos[2];

  spectral_rad_jacEmpty(spectral_rad_jac, freq_grid, jac_targets);

  if (jac_targets.find(SurfaceKeyVal{key}) == jac_targets.surf.end()) {
    spectral_rad = from_temp(freq_grid, surf_field.single_value(key, lat, lon));
    return;
  }

  // The derivatives of the temperature, by its stored values or, for the data of a model, by those of its inputs
  SurfaceKeyedFlatWeights derivatives;
  const Numeric           t = surf_field.single_value(derivatives, key, lat, lon);
  spectral_rad              = from_temp(freq_grid, t);

  FlatWeights weights;
  jac_targets.state_weights(weights, derivatives);
  for (Size i = 0; i < freq_grid.size(); i++) {
    const Numeric dBdt = dplanck_dt(freq_grid[i], t);
    for (const auto& [j, w] : weights) spectral_rad_jac[i, j] += w * Stokvec{dBdt};
  }
}

void spectral_radDefaultTransmission(StokvecVector&         spectral_rad,
                                     StokvecMatrix&         spectral_rad_jac,
                                     const AscendingGrid&   freq_grid,
                                     const JacobianTargets& jac_targets) {
  ARTS_TIME_REPORT

  const Index nf = freq_grid.size();
  const Index nq = jac_targets.x_size();

  spectral_rad_jac.resize(nf, nq);
  spectral_rad_jac = 0.0;

  spectral_rad.resize(nf);
  spectral_rad = 1;
}
