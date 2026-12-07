/*===========================================================================
  ===  File description
  ===========================================================================*/

#include <arts_omp.h>
#include <atm.h>
#include <compare.h>
#include <configtypes.h>
#include <debug.h>
#include <jacobian.h>
#include <path_point.h>
#include <physics_funcs.h>
#include <rtepack.h>
#include <sun.h>
#include <sun_methods.h>
#include <workspace.h>

#include <algorithm>

#include "workspace_class.h"

/*!
  \file   m_sun.cc
  \author Jon Petersen  <jon.petersen@studium.uni-hamburg.de>
          Manfred Brath  <manfred.brath@.uni-hamburg.de>
  \date   2021-02-08

  \brief  Workspace functions related to simulation of radiation fluxes.

  These functions are listed in the doxygen documentation as entries of the
  file auto_md.h.
*/

using Constant::pi;

/*===========================================================================
  === The functions
  ===========================================================================*/

/* Workspace method: Doxygen documentation will be auto-generated */
void sunFromGrid(Sun& sun,
                 // Inputs:
                 const AscendingGrid& f_grid,
                 const Numeric&       latitude,
                 const Numeric&       longitude,
                 const GriddedField2& sun_spectrum_raw,
                 const Numeric&       radius,
                 const Numeric&       distance,
                 const Numeric&       temperature,
                 const String&        description) {
  ARTS_TIME_REPORT

  // some sanity checks
  if (distance < radius)
    arts::user_error(
        "The distance to the center of the sun ({} m) \n"
        " is smaller than the radius of the sun ({} m)",
        distance,
        radius);

  // init sun
  sun.description = description;
  sun.radius      = radius;
  sun.distance    = distance;
  sun.latitude    = latitude;
  sun.longitude   = longitude;

  // The position must be usable before the spectrum is interpolated
  sun.require_placeable();

  sun.spectrum = regrid_sun_spectrum(sun_spectrum_raw, f_grid, temperature);  // set spectrum
}

/* Workspace method: Doxygen documentation will be auto-generated */
void sunBlackbody(Sun& sun,
                  // Inputs:
                  const AscendingGrid& freq_grid,
                  const Numeric&       latitude,
                  const Numeric&       longitude,
                  const Numeric&       radius,
                  const Numeric&       distance,
                  const Numeric&       temperature) {
  ARTS_TIME_REPORT

  // some sanity checks
  if (distance < radius)
    arts::user_error(
        "The distance to the center of the sun ({} m) \n"
        " is smaller than the radius of the sun ({} m)",
        distance,
        radius);

  sun.description = "Blackbody sun";
  sun.radius      = radius;
  sun.distance    = distance;
  sun.latitude    = latitude;
  sun.longitude   = longitude;

  // The position must be usable before the spectrum is built
  sun.require_placeable();

  // spectrum
  sun.spectrum = Matrix(freq_grid.size(), 4, 0.);

  planck(sun.spectrum[joker, 0], freq_grid, temperature);
  sun.spectrum *= pi;  // outgoing flux at the surface of the sun.
}

void sun_pathFromObserverAgenda(const Workspace&             ws,
                                ArrayOfPropagationPathPoint& sun_path,
                                const SurfaceField&          surf_field,
                                const Agenda&                ray_path_obs_agenda,
                                const Sun&                   sun,
                                const Vector3&               observer_pos,
                                const Numeric&               angle_cut,
                                const Index&                 refinements,
                                const Index&                 just_hit) {
  ARTS_TIME_REPORT

  find_sun_path(ws, sun_path, sun, ray_path_obs_agenda, surf_field, observer_pos, angle_cut, refinements, just_hit);
}

void ray_path_suns_pathFromPathObserver(const Workspace&                           ws,
                                        ArrayOfArrayOfArrayOfPropagationPathPoint& ray_path_suns_path,
                                        const SurfaceField&                        surf_field,
                                        const Agenda&                              ray_path_obs_agenda,
                                        const ArrayOfPropagationPathPoint&         ray_path,
                                        const ArrayOfSun&                          suns,
                                        const Numeric&                             angle_cut,
                                        const Index&                               refinements,
                                        const Index&                               just_hit) {
  ARTS_TIME_REPORT

  if (angle_cut < 0.0) arts::user_error("angle_cut must be positive");

  const Size np    = ray_path.size();
  const Size nsuns = suns.size();

  ray_path_suns_path.resize(np);
  for (auto& p : ray_path_suns_path) p.resize(nsuns);

  if (arts_omp_in_parallel() and static_cast<Index>(np * nsuns) >= arts_omp_get_max_threads()) {
    for (Size i = 0; i < np; ++i) {
      for (Size j = 0; j < nsuns; ++j) {
        sun_pathFromObserverAgenda(ws,
                                   ray_path_suns_path[i][j],
                                   surf_field,
                                   ray_path_obs_agenda,
                                   suns[j],
                                   ray_path[i].pos,
                                   angle_cut,
                                   refinements,
                                   just_hit);
      }
    }
  } else {
    String error{};

#pragma omp parallel for collapse(2)
    for (Size i = 0; i < np; ++i) {
      for (Size j = 0; j < nsuns; ++j) {
        try {
          sun_pathFromObserverAgenda(ws,
                                     ray_path_suns_path[i][j],
                                     surf_field,
                                     ray_path_obs_agenda,
                                     suns[j],
                                     ray_path[i].pos,
                                     angle_cut,
                                     refinements,
                                     just_hit);
        } catch (const std::exception& e) {
#pragma omp critical
          error += e.what();
        }
      }
    }

    if (error.size()) arts::user_error("{}", error);
  }
}

void spectral_propmat_scatInit(PropmatVector& spectral_propmat_scat, const AscendingGrid& freq_grid) {
  ARTS_TIME_REPORT

  spectral_propmat_scat.resize(freq_grid.size());
  spectral_propmat_scat = Propmat{0.0};
}

void spectral_propmat_scatAirSimple(PropmatVector&       spectral_propmat_scat,
                                    const AscendingGrid& freq_grid,
                                    const AtmPoint&      atm_point) {
  const Size nf = freq_grid.size();

  static constexpr std::array coefficients{3.9729066, 4.6547659e-2, 4.5055995e-4, 2.3229848e-5};

  const Numeric nd = number_density(atm_point.pressure, atm_point.temperature);
  for (Size f = 0; f < nf; f++) {
    const Numeric wavelen = Conversion::freq2wavelen(freq_grid[f]) * 1e6;
    Numeric       sum     = 0;
    Numeric       pows    = 1;
    for (auto& coef : coefficients) {
      sum  += coef * pows;
      pows /= Math::pow2(wavelen);
    }
    spectral_propmat_scat[f].A() += 1e-32 * nd * sum / Math::pow4(wavelen);
  }
}

void spectral_propmat_scat_pathFromPath(const Workspace&            ws,
                                        ArrayOfPropmatVector&       spectral_propmat_scat_path,
                                        const Agenda&               spectral_propmat_scat_agenda,
                                        const ArrayOfAscendingGrid& freq_grid_path,
                                        const ArrayOfAtmPoint&      atm_path) {
  ARTS_TIME_REPORT

  const Size np = freq_grid_path.size();

  spectral_propmat_scat_path.resize(np);
  if (arts_omp_in_parallel()) {
    for (Size ip = 0; ip < np; ip++) {
      spectral_propmat_scat_agendaExecute(
          ws, spectral_propmat_scat_path[ip], freq_grid_path[ip], atm_path[ip], spectral_propmat_scat_agenda);
    }
  } else {
    String error{};
#pragma omp parallel for
    for (Size ip = 0; ip < np; ip++) {
      try {
        spectral_propmat_scat_agendaExecute(
            ws, spectral_propmat_scat_path[ip], freq_grid_path[ip], atm_path[ip], spectral_propmat_scat_agenda);
      } catch (const std::exception& e) {
#pragma omp critical
        error += e.what();
      }
    }

    if (error.size()) arts::user_error("{}", error);
  }
}

void spectral_rad_srcvec_pathAddScattering(SourceVector&                 spectral_rad_srcvec_path,
                                           const ArrayOfStokvecVector&   spectral_rad_scat_path,
                                           const ArrayOfSpectralPropmat& spectral_propmat_path) {
  ARTS_TIME_REPORT

  const Size np = spectral_propmat_path.size();

  if (np == 0) return;

  const Size nf = spectral_propmat_path.front().K.size();

#pragma omp parallel for collapse(2) if (!arts_omp_in_parallel())
  for (Size ip = 0; ip < np; ip++) {
    for (Size iv = 0; iv < nf; iv++) {
      spectral_rad_srcvec_path.J[iv, ip] += inv(spectral_propmat_path[ip].K[iv]) * spectral_rad_scat_path[ip][iv];
    }
  }
}

namespace {
/** Rejects the targets whose derivatives would need the analytical derivatives of a first-order sun source
 *
 * The source has none, so a field target must be manual, computed by
 * perturbation with no targets at all.  A target that overlaps another takes
 * its model state, and so its perturbation, from that original.  Sensor and
 * error targets are never analytical in the radiance, and line targets cannot
 * be manual.
 */
void check_first_order_sun_targets(const JacobianTargets& jac_targets) {
  const auto analytical = [](const auto& targets) {
    return stdr::any_of(targets, [](const auto& t) { return not t.manual and not Jacobian::is_overlap(t); });
  };

  if (analytical(jac_targets.atm) or analytical(jac_targets.atm_spectral) or analytical(jac_targets.surf) or
      analytical(jac_targets.surf_spectral) or analytical(jac_targets.subsurf) or
      analytical(jac_targets.subsurf_spectral) or not jac_targets.line.empty())
    arts::user_error(R"(First-order sun scattering has no analytical derivatives.

All atmospheric, surface and subsurface targets in *jac_targets* must be manual, so that their
derivatives are computed by perturbation, and there can be no line targets.  Sensor and error
targets are allowed.

jac_targets:
{}
)",
                     jac_targets);
}
}  // namespace

void spectral_rad_scat_pathSunsFirstOrderRayleigh(const Workspace& ws,
                                                  // [np, nf]:
                                                  ArrayOfStokvecVector& spectral_rad_scat_path,
                                                  // [np, nf]:
                                                  const ArrayOfPropmatVector& spectral_propmat_scat_path,
                                                  // [np]:
                                                  const ArrayOfPropagationPathPoint& ray_path,
                                                  // [np, suns, np2]:
                                                  const ArrayOfArrayOfArrayOfPropagationPathPoint& ray_path_suns_path,
                                                  // [nsuns]:
                                                  const ArrayOfSun& suns,
                                                  // [njac]:
                                                  const JacobianTargets& jac_targets,
                                                  // [nf]:
                                                  const AscendingGrid&       freq_grid,
                                                  const AtmField&            atm_field,
                                                  const SurfaceField&        surf_field,
                                                  const Agenda&              spectral_propmat_agenda,
                                                  const TransmittanceOption& rte_option,
                                                  const Numeric&             depolarization_factor,
                                                  const Index&               hse_jac) try {
  ARTS_TIME_REPORT

  check_first_order_sun_targets(jac_targets);

  const Size np = ray_path.size();
  if (np != ray_path_suns_path.size()) arts::user_error("Bad ray_path_suns_path: incorrect number of path points");

  const Size nsuns = suns.size();
  if (stdr::any_of(ray_path_suns_path, Cmp::ne(nsuns), &ArrayOfArrayOfPropagationPathPoint::size))
    arts::user_error("Bad ray_path_suns_path: incorrect number of suns");

  const Size nf = freq_grid.size();

  StokvecVector       spectral_rad{};
  StokvecMatrix       spectral_rad_jac{};
  StokvecVector       spectral_rad_bkg{};
  const StokvecMatrix spectral_rad_bkg_jac(nf, 0);

  //! The derivatives along the paths to the suns are not used, see check_first_order_sun_targets
  const JacobianTargets no_targets{};

  spectral_rad_scat_path.resize(np);
  for (auto& p : spectral_rad_scat_path) {
    p.resize(nf);
    p = 0;
  }

  String error{};

#pragma omp parallel for firstprivate( \
        spectral_rad, spectral_rad_jac, spectral_rad_bkg, spectral_rad_bkg_jac) if (not arts_omp_in_parallel())
  for (Size ip = 0; ip < np; ip++) {
    try {
      auto& spectral_rad_scattered = spectral_rad_scat_path[ip];

      const auto& spectral_propmat_scat = spectral_propmat_scat_path[ip];
      const auto& ray_point             = ray_path[ip];
      const auto& suns_path             = ray_path_suns_path[ip];

      for (Size isun = 0; isun < nsuns; isun++) {
        const auto& sun_path = suns_path[isun];
        const auto& sun      = suns[isun];

        spectral_radSunOrCosmicBackground(spectral_rad_bkg, freq_grid, sun_path, sun, surf_field);

        spectral_radClearskyBackgroundTransmission(ws,
                                                   spectral_rad,
                                                   spectral_rad_jac,
                                                   atm_field,
                                                   freq_grid,
                                                   no_targets,
                                                   sun_path,
                                                   rte_option,
                                                   spectral_propmat_agenda,
                                                   spectral_rad_bkg,
                                                   spectral_rad_bkg_jac,
                                                   surf_field,
                                                   hse_jac);

        // irradiance ratio
        const Numeric radiance_2_irradiance =
            pi * suns[isun].sin_alpha_squared(sun_path.back().pos, surf_field.ellipsoid);

        const Muelmat scatmat =
            rtepack::rayleigh_scattering(sun_path.front().los, ray_point.los, depolarization_factor) / (4 * pi);

        // Add the source to the target
        for (Size iv = 0; iv < nf; iv++) {
          spectral_rad_scattered[iv] += spectral_propmat_scat[iv] * scatmat * radiance_2_irradiance * spectral_rad[iv];
        }
      }
    } catch (const std::exception& e) {
#pragma omp critical
      error += e.what();
    }
  }

  if (error.size()) arts::user_error("{}", error);
}
ARTS_METHOD_ERROR_CATCH

void spectral_rad_scat_pathSunsFirstOrder(const Workspace&                                 ws,
                                          ArrayOfStokvecVector&                            spectral_rad_scat_path,
                                          const ArrayOfPropagationPathPoint&               ray_path,
                                          const ArrayOfArrayOfArrayOfPropagationPathPoint& ray_path_suns_path,
                                          const ArrayOfSun&                                suns,
                                          const JacobianTargets&                           jac_targets,
                                          const AscendingGrid&                             freq_grid,
                                          const AtmField&                                  atm_field,
                                          const AtmSpectralField&                          atm_spectral_field,
                                          const SurfaceField&                              surf_field,
                                          const ArrayOfScatteringSpecies&                  scattering_species,
                                          const Agenda&                                    spectral_propmat_agenda,
                                          const TransmittanceOption&                       rte_option,
                                          const Index&                                     hse_jac) try {
  ARTS_TIME_REPORT

  check_first_order_sun_targets(jac_targets);
  if (scattering_species.species.empty()) arts::user_error("No scattering species");

  const Size np = ray_path.size();
  if (np != ray_path_suns_path.size()) arts::user_error("Bad ray_path_suns_path: incorrect number of path points");

  const Size nsuns = suns.size();
  if (stdr::any_of(ray_path_suns_path, Cmp::ne(nsuns), &ArrayOfArrayOfPropagationPathPoint::size))
    arts::user_error("Bad ray_path_suns_path: incorrect number of suns");

  const Size nf = freq_grid.size();
  spectral_rad_scat_path.resize(np);
  for (auto& p : spectral_rad_scat_path) {
    p.resize(nf);
    p = 0.0;
  }

  //! The derivatives along the paths to the suns are not used, see check_first_order_sun_targets
  const JacobianTargets no_targets{};

  String error{};

#pragma omp parallel for if (not arts_omp_in_parallel())
  for (Size ip = 0; ip < np; ++ip) {
    try {
      StokvecVector       spectral_rad;
      StokvecMatrix       spectral_rad_jac;
      StokvecVector       spectral_rad_bkg;
      const StokvecMatrix spectral_rad_bkg_jac(nf, 0);

      const auto& ray_point = ray_path[ip];
      const auto  atm_point = atm_field.at(ray_point.pos);
      const auto  spectral_point =
          atm_spectral_field.at(freq_grid, ray_point.pos[0], ray_point.pos[1], ray_point.pos[2]);

      for (Size isun = 0; isun < nsuns; ++isun) {
        const auto& sun_path = ray_path_suns_path[ip][isun];
        const auto& sun      = suns[isun];

        spectral_radSunOrCosmicBackground(spectral_rad_bkg, freq_grid, sun_path, sun, surf_field);
        spectral_radClearskyBackgroundTransmission(ws,
                                                   spectral_rad,
                                                   spectral_rad_jac,
                                                   atm_field,
                                                   freq_grid,
                                                   no_targets,
                                                   sun_path,
                                                   rte_option,
                                                   spectral_propmat_agenda,
                                                   spectral_rad_bkg,
                                                   spectral_rad_bkg_jac,
                                                   surf_field,
                                                   hse_jac);

        const Numeric radiance_to_irradiance = pi * sun.sin_alpha_squared(sun_path.back().pos, surf_field.ellipsoid);
        const Vector2 incoming               = sun_path.front().los;
        const Vector2 outgoing               = ray_point.los;
        Numeric       delta_aa               = outgoing[1] - incoming[1];
        while (delta_aa < -180.0) delta_aa += 360.0;
        while (delta_aa > 180.0) delta_aa -= 360.0;
        auto za_scat_grid =
            std::make_shared<scattering::ZenithAngleGrid>(scattering::IrregularZenithAngleGrid(Vector{outgoing[0]}));
        const auto bulk = scattering_species.aro_gridded(
            atm_point, spectral_point, freq_grid, Vector{incoming[0]}, Vector{delta_aa}, std::move(za_scat_grid));
        if (not bulk.phase_matrix) arts::user_error("The scattering species returned no phase matrix");

        for (Size iv = 0; iv < nf; ++iv) {
          const Muelmat& phase            = (*bulk.phase_matrix)[0, iv, 0, 0, 0];
          spectral_rad_scat_path[ip][iv] += phase * radiance_to_irradiance * spectral_rad[iv];
        }
      }
    } catch (const std::exception& e) {
#pragma omp critical
      error += e.what();
    }
  }

  if (error.size()) arts::user_error("{}", error);
}
ARTS_METHOD_ERROR_CATCH
