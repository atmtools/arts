#include <arts_conversions.h>
#include <arts_omp.h>
#include <geodetic.h>
#include <workspace.h>

namespace {
Vector2 specular_losNormal(const Vector2& normal, const Vector2& los, const Vector3& pos, const Vector2& ell) {
  const auto [ecef_pos, ecef_los] = geodetic_los2ecef(pos, los, ell);
  const auto [_, ecef_normal]     = geodetic_los2ecef(pos, normal, ell);

  // Specular direction is 2(dn*di)dn-di, where dn is the normal vector
  const Numeric fac       = 2 * dot(ecef_normal, ecef_los);
  const Vector3 ecef_spec = {
      fac * ecef_normal[0] - ecef_los[0], fac * ecef_normal[1] - ecef_los[1], fac * ecef_normal[2] - ecef_los[2]};

  return ecef2geodetic_los(ecef_pos, normalized(ecef_spec), ell).second;
}
}  // namespace

void spectral_surf_reflFlatRealFresnel(MuelmatVector&              spectral_surf_refl,
                                       MuelmatMatrix&              spectral_surf_refl_jac,
                                       const AscendingGrid&        freq_grid,
                                       const SurfaceField&         surf_field,
                                       const PropagationPathPoint& ray_point,
                                       const JacobianTargets&      jac_targets) try {
  ARTS_TIME_REPORT

  //! NOTE: Feel free to change the name and style of this key, it is unique to this method
  const SurfacePropertyTag refraction_target{"scalar refractive index"};

  if (not surf_field.contains(refraction_target))
    arts::user_error(R"--(Missing key property tag for method.

Tag "scalar refractive index" not in the surface field.

surf_field:
{}
)--",
                     surf_field);

  const auto&        pos        = ray_point.pos;
  const auto&        los        = ray_point.los;
  const auto&        ell        = surf_field.ellipsoid;
  const Numeric      lat        = pos[1];
  const Numeric      lon        = pos[2];
  const SurfacePoint surf_point = surf_field.at(lat, lon);
  const Numeric      n1         = ray_point.nreal;
  const Numeric      n2         = surf_point[refraction_target];
  const Size         nf         = freq_grid.size();

  spectral_surf_refl.resize(nf);
  spectral_surf_refl_jac.resize(jac_targets.target_count(), nf);

  // Incidence angle [deg] from the normal; the path los and the surface normal
  // are in opposite senses, so the angle between them is not the incidence angle
  const Numeric theta = Conversion::rad2deg(std::acos(std::clamp(
      std::abs(dot(geodetic_los2ecef(pos, los, ell).second, geodetic_los2ecef(pos, surf_point.normal, ell).second)),
      Numeric{0},
      Numeric{1})));

  const auto [Rv, Rh] = fresnel(n1, n2, theta);

  const Muelmat R        = rtepack::fresnel_reflectance(Rv, Rh);
  spectral_surf_refl     = R;
  spectral_surf_refl_jac = Muelmat{0.0};

  for (auto& target : jac_targets.surf) {
    if (target.type == refraction_target) {
      const auto [Rv2, Rh2] = fresnel(n1, n2 + 1e-3, theta);

      const Muelmat dR = 1000. * (rtepack::fresnel_reflectance(Rv2, Rh2) - R);

      spectral_surf_refl_jac[target.target_pos] = dR;
    }
  }
}
ARTS_METHOD_ERROR_CATCH

void spectral_surf_reflFlatScalar(MuelmatVector&              spectral_surf_refl,
                                  MuelmatMatrix&              spectral_surf_refl_jac,
                                  const AscendingGrid&        freq_grid,
                                  const SurfaceField&         surf_field,
                                  const PropagationPathPoint& ray_point,
                                  const JacobianTargets&      jac_targets) try {
  ARTS_TIME_REPORT

  //! NOTE: Feel free to change the name and style of this key, it is unique to this method
  const SurfacePropertyTag reflectance_target{"flat scalar reflectance"};

  if (not surf_field.contains(reflectance_target))
    arts::user_error(R"--(Missing key property tag for method.

Tag "flat scalar reflectance" not in the surface field.

surf_field:
{}
)--",
                     surf_field);

  const Numeric      lat        = ray_point.pos[1];
  const Numeric      lon        = ray_point.pos[2];
  const SurfacePoint surf_point = surf_field.at(lat, lon);
  const Numeric      R          = surf_point[reflectance_target];
  const Size         nf         = freq_grid.size();

  if (R < 0.0 or R > 1.0) arts::user_error("Flat scalar reflectance must be between 0 and 1, but is {}.", R);

  spectral_surf_refl.resize(nf);
  spectral_surf_refl_jac.resize(jac_targets.target_count(), nf);

  // An isotropic mirror, Rv = -Rh = sqrt(R): a power reflectance has no phase between them
  spectral_surf_refl     = rtepack::power_reflectance(R);
  spectral_surf_refl_jac = Muelmat{0.0};

  for (auto& target : jac_targets.surf) {
    if (target.type == reflectance_target) {
      spectral_surf_refl_jac[target.target_pos] = rtepack::power_reflectance(1.0);
    }
  }
}
ARTS_METHOD_ERROR_CATCH

void spectral_radSurfaceReflectance(const Workspace&               ws,
                                    StokvecVector&                 spectral_rad,
                                    StokvecMatrix&                 spectral_rad_jac,
                                    const AscendingGrid&           freq_grid,
                                    const AtmField&                atm_field,
                                    const SurfaceField&            surf_field,
                                    const SubsurfaceField&         subsurf_field,
                                    const AtmSpectralField&        atm_spectral_field,
                                    const SurfaceSpectralField&    surf_spectral_field,
                                    const SubsurfaceSpectralField& subsurf_spectral_field,
                                    const JacobianTargets&         jac_targets,
                                    const PropagationPathPoint&    ray_point,
                                    const Agenda&                  spectral_rad_observer_agenda,
                                    const Agenda&                  spectral_rad_closed_surface_agenda,
                                    const Agenda&                  spectral_surf_refl_agenda) try {
  ARTS_TIME_REPORT

  const Size         NF         = freq_grid.size();
  const Size         NX         = jac_targets.x_size();
  const Numeric      lat        = ray_point.pos[1];
  const Numeric      lon        = ray_point.pos[2];
  const SurfacePoint surf_point = surf_field.at(lat, lon);

  MuelmatVector spectral_surf_refl;
  MuelmatMatrix spectral_surf_refl_jac;
  spectral_surf_refl_agendaExecute(ws,
                                   spectral_surf_refl,
                                   spectral_surf_refl_jac,
                                   freq_grid,
                                   surf_field,
                                   ray_point,
                                   jac_targets,
                                   spectral_surf_refl_agenda);

  // Get the direction of the incoming radiation
  const Vector2 los = specular_losNormal(surf_point.normal, ray_point.los, ray_point.pos, surf_field.ellipsoid);

  ArrayOfPropagationPathPoint ray_path;
  StokvecVector               spectral_rad_surface;
  StokvecMatrix               spectral_rad_jac_surface;

  spectral_rad_observer_agendaExecute(ws,
                                      spectral_rad,
                                      spectral_rad_jac,
                                      ray_path,
                                      freq_grid,
                                      jac_targets,
                                      ray_point.pos,
                                      los,
                                      atm_field,
                                      surf_field,
                                      subsurf_field,
                                      atm_spectral_field,
                                      surf_spectral_field,
                                      subsurf_spectral_field,
                                      spectral_rad_observer_agenda);

  spectral_rad_surface_agendaExecute(ws,
                                     spectral_rad_surface,
                                     spectral_rad_jac_surface,
                                     freq_grid,
                                     jac_targets,
                                     ray_point,
                                     surf_field,
                                     subsurf_field,
                                     spectral_rad_closed_surface_agenda);

#pragma omp parallel for collapse(2) if (not arts_omp_in_parallel())
  for (Size j = 0; j < NX; j++) {
    for (Size i = 0; i < NF; i++) {
      spectral_rad_jac[j, i] =
          rtepack::reflection(spectral_rad_jac[j, i], spectral_surf_refl[i], spectral_rad_jac_surface[j, i]);
    }
  }

  std::vector<std::pair<Index, Numeric>> weights;
  for (auto& target : jac_targets.surf) {
    surf_field[target.type].flat_weight(weights, lat, lon);

#pragma omp parallel for if (not arts_omp_in_parallel())
    for (Size i = 0; i < NF; i++) {
      for (const auto& [j, w] : weights) {
        spectral_rad_jac[j + target.x_start, i] +=
            w * rtepack::dreflection(
                    spectral_rad[i], spectral_surf_refl_jac[target.target_pos, i], spectral_rad_surface[i]);
      }
    }
  }

#pragma omp parallel for if (not arts_omp_in_parallel())
  for (Size i = 0; i < NF; i++) {
    spectral_rad[i] = rtepack::reflection(spectral_rad[i], spectral_surf_refl[i], spectral_rad_surface[i]);
  }
}
ARTS_METHOD_ERROR_CATCH

void spectral_radSurfaceDepolarization(StokvecVector&              spectral_rad,
                                       StokvecMatrix&              spectral_rad_jac,
                                       const AscendingGrid&        freq_grid,
                                       const SurfaceSpectralField& surf_spectral_field,
                                       const JacobianTargets&      jac_targets,
                                       const PropagationPathPoint& ray_point) try {
  ARTS_TIME_REPORT

  const SurfaceSpectralPropertyTag key{"depolarization factor"};

  const Size nf = freq_grid.size();
  const Size nx = jac_targets.x_size();
  if (spectral_rad.size() != nf or spectral_rad_jac.nrows() != static_cast<Index>(nx) or
      spectral_rad_jac.ncols() != static_cast<Index>(nf))
    arts::user_error(
        "*spectral_rad* has {} and *spectral_rad_jac* {:B,} values, but there are {} frequencies and {} "
        "model state elements",
        spectral_rad.size(),
        spectral_rad_jac.shape(),
        nf,
        nx);

  const Numeric lat         = ray_point.latitude();
  const Numeric lon         = ray_point.longitude();
  const auto&   data        = surf_spectral_field[key];
  const Vector  depolarized = data.at(freq_grid, lat, lon);

  // The linear polarization leaving the surface is scaled by one minus the factor
  for (Size iv = 0; iv < nf; iv++) {
    const Numeric scale = 1.0 - depolarized[iv];
    for (Size ix = 0; ix < nx; ix++) {
      spectral_rad_jac[ix, iv].Q() *= scale;
      spectral_rad_jac[ix, iv].U() *= scale;
    }
  }

  // The derivative by the factor at a frequency is -(Q, U), mapped to the state by the weights at that frequency
  std::vector<std::pair<Index, Numeric>> weights;
  for (const auto& target : jac_targets.surf_spectral) {
    if (target.type != key) continue;
    for (Size iv = 0; iv < nf; iv++) {
      data.flat_weight(weights, freq_grid[iv], lat, lon);
      for (const auto& [j, w] : weights)
        spectral_rad_jac[target.x_start + j, iv] += w * Stokvec{0.0, -spectral_rad[iv].Q(), -spectral_rad[iv].U(), 0.0};
    }
  }

  for (Size iv = 0; iv < nf; iv++) {
    spectral_rad[iv].Q() *= 1.0 - depolarized[iv];
    spectral_rad[iv].U() *= 1.0 - depolarized[iv];
  }
}
ARTS_METHOD_ERROR_CATCH
