#include <arts_conversions.h>
#include <arts_omp.h>
#include <disort.h>
#include <spectral_radiance_unit.h>
#include <workspace.h>

#include <algorithm>
#include <format>

namespace {
//! Scratch for the radiances at the top level, one per thread
struct top_level_scratch {
  disort::u_data   u{};
  Vector           ims{};
  disort::tms_data tms{};
};

/** The corrected radiances of a solved dis at every level, from the top down
 *
 * gridded_u_corr gives the bottom of every layer, which are all levels but the
 * first, so the first level, at zero optical depth, is evaluated by itself.
 *
 * @param[out] out [nlevel, nazimuth, nquad] Radiances, nlevel the number of layers plus one
 * @param tms [nlayer, nazimuth, nquad] Scratch of gridded_u_corr
 * @param ims [nlayer, nazimuth, nquad / 2] Scratch of gridded_u_corr
 * @param top Scratch for the first level
 * @param dis A solved Disort
 * @param phis The azimuth angles
 */
void level_radiances(Tensor3View              out,
                     Tensor3View              tms,
                     Tensor3View              ims,
                     top_level_scratch&       top,
                     const disort::main_data& dis,
                     const AziGrid&           phis) {
  dis.gridded_u_corr(out[Range(1, out.npages() - 1)], tms, ims, phis);
  for (Size j = 0; j < phis.size(); j++) {
    dis.u_corr(top.u, top.ims, top.tms, 0.0, phis[j]);
    out[0, j] = top.u.intensities;
  }
}

/** The fluxes of a solved dis at every level, from the top down
 *
 * gridded_flux gives the bottom of every layer, which are all levels but the
 * first, so the first level, at zero optical depth, is evaluated by itself.
 *
 * @param[out] out Fluxes with one value per level, nlevel the number of layers plus one
 * @param iv The frequency index in out
 * @param dis A solved Disort
 */
void level_fluxes(FluxComponentsProfile& out, const Index iv, const disort::main_data& dis) {
  const Index         nl = out.alt_grid.size();
  const AscendingGrid tau_top{0.0};
  const Range         top{0, 1}, rest{1, nl - 1};

  VectorView up = out.up[iv], down_diffuse = out.down_diffuse[iv], down_direct = out.down_direct[iv],
             dfdt = out.dfdt[iv];

  dis.ungridded_flux(up[top], down_diffuse[top], down_direct[top], dfdt[top], tau_top);
  dis.gridded_flux(up[rest], down_diffuse[rest], down_direct[rest], dfdt[rest]);
}
}  // namespace

////////////////////////////////////////////////////////////////////////
// Core Disort
////////////////////////////////////////////////////////////////////////

void disort_spectral_rad_fieldCalc(DisortRadiance&       disort_spectral_rad_field,
                                   ZenGriddedField1&     quadrature,
                                   const DisortSettings& disort_settings,
                                   const AziGrid&        phis) try {
  ARTS_TIME_REPORT

  const Index nv    = disort_settings.frequency_count();
  const Index np    = disort_settings.layer_count();
  const Index nquad = disort_settings.quadrature_dimension;

  disort::main_data dis = disort_settings.init();
  Tensor3           ims(np, phis.size(), nquad / 2);
  Tensor3           tms(np, phis.size(), nquad);

  //! Supplementary outputs
  quadrature = dis.gridded_weights();

  //! Main output
  disort_spectral_rad_field.resize(
      disort_settings.freq_grid, disort_settings.alt_grid, phis, ZenGrid{quadrature.grid<0>()});

  top_level_scratch top;

  String error;
#pragma omp parallel for if (arts_omp_parallel(static_cast<Size>(nv))) firstprivate(dis, tms, ims, top)
  for (Index iv = 0; iv < nv; iv++) {
    try {
      disort_settings.set(dis, iv);
      level_radiances(disort_spectral_rad_field.data[iv], tms, ims, top, dis, phis);
    } catch (const std::exception& e) {
#pragma omp critical
      if (error.empty()) error = e.what();
    }
  }

  //! FIXME: It would be nice to remove this if the internal angles can be solved
  disort_spectral_rad_field.sort(dis.mu());

  if (error.size()) arts::user_error("Error occurred in disort-spectral:\n{}", error);
}
ARTS_METHOD_ERROR_CATCH

void spectral_flux_components_profileDisortCalc(FluxComponentsProfile& spectral_flux_components_profile,
                                                const DisortSettings&  disort_settings) try {
  ARTS_TIME_REPORT

  const Index nv = disort_settings.frequency_count();

  spectral_flux_components_profile.resize(disort_settings.freq_grid, disort_settings.alt_grid);

  disort::main_data dis = disort_settings.init();

  String error;

#pragma omp parallel for if (arts_omp_parallel(static_cast<Size>(nv))) firstprivate(dis)
  for (Index iv = 0; iv < nv; iv++) {
    try {
      disort_settings.set(dis, iv);

      level_fluxes(spectral_flux_components_profile, iv, dis);
    } catch (const std::exception& e) {
#pragma omp critical
      if (error.empty()) error = e.what();
    }
  }

  if (error.size()) arts::user_error("Error occurred in disort:\n{}", error);
}
ARTS_METHOD_ERROR_CATCH

////////////////////////////////////////////////////////////////////////
// Coupled Disort
////////////////////////////////////////////////////////////////////////

void disort_spectral_rad_fieldCoupledCalc(DisortRadiance&       disort_spectral_rad_field,
                                          ZenGriddedField1&     quadrature,
                                          const DisortSettings& atm_disort_settings,
                                          const DisortSettings& subsurf_disort_settings,
                                          const AziGrid&        phis,
                                          const Numeric&        tolerance,
                                          const Index&          max_iterations,
                                          const Numeric&        relaxation) try {
  ARTS_TIME_REPORT

  const Index nv    = atm_disort_settings.frequency_count();
  const Index np    = atm_disort_settings.layer_count();
  const Index nquad = atm_disort_settings.quadrature_dimension;

  disort::main_data dis_atm     = atm_disort_settings.init();
  disort::main_data dis_subsurf = subsurf_disort_settings.init();
  Tensor3           ims(np, phis.size(), nquad / 2);
  Tensor3           tms(np, phis.size(), nquad);

  //! The scratch of the subsurface has its own number of layers
  const Index ns            = subsurf_disort_settings.layer_count();
  const Index nquad_subsurf = subsurf_disort_settings.quadrature_dimension;
  Tensor3     subsurf_ims(ns, phis.size(), nquad_subsurf / 2);
  Tensor3     subsurf_tms(ns, phis.size(), nquad_subsurf);

  //! Supplementary outputs
  quadrature = dis_atm.gridded_weights();

  //! Main outputs
  DisortRadiance disort_atm_spectral_rad_field, disort_subsurf_spectral_rad_field;
  disort_atm_spectral_rad_field.resize(
      atm_disort_settings.freq_grid, atm_disort_settings.alt_grid, phis, quadrature.grid<0>());
  disort_subsurf_spectral_rad_field.resize(
      subsurf_disort_settings.freq_grid, subsurf_disort_settings.alt_grid, phis, quadrature.grid<0>());

  top_level_scratch top;

  String error;
#pragma omp parallel for if (arts_omp_parallel(static_cast<Size>(nv))) \
    firstprivate(dis_atm, dis_subsurf, tms, ims, subsurf_tms, subsurf_ims, top)
  for (Index iv = 0; iv < nv; iv++) {
    try {
      atm_disort_settings.set(dis_atm, iv);
      subsurf_disort_settings.set(dis_subsurf, iv);

      const auto _ = disort::couple(dis_atm, dis_subsurf, tolerance, max_iterations, relaxation);

      level_radiances(disort_atm_spectral_rad_field.data[iv], tms, ims, top, dis_atm, phis);
      level_radiances(disort_subsurf_spectral_rad_field.data[iv], subsurf_tms, subsurf_ims, top, dis_subsurf, phis);
    } catch (const std::exception& e) {
#pragma omp critical
      if (error.empty()) error = e.what();
    }
  }

  if (error.size()) arts::user_error("Error occurred in disort-spectral:\n{}", error);

  //! FIXME: It would be nice to remove this if the internal angles can be solved
  disort_atm_spectral_rad_field.sort(dis_atm.mu());
  disort_subsurf_spectral_rad_field.sort(dis_subsurf.mu());

  disort_spectral_rad_field = disort_atm_spectral_rad_field.combine(disort_subsurf_spectral_rad_field);
}
ARTS_METHOD_ERROR_CATCH

void spectral_flux_components_profileDisortCoupledCalc(FluxComponentsProfile& spectral_flux_components_profile,
                                                       const DisortSettings&  atm_disort_settings,
                                                       const DisortSettings&  subsurf_disort_settings,
                                                       const Numeric&         tolerance,
                                                       const Index&           max_iterations,
                                                       const Numeric&         relaxation) try {
  ARTS_TIME_REPORT

  const Index nv = atm_disort_settings.frequency_count();

  FluxComponentsProfile disort_atm_spectral_flux_field, disort_subsurf_spectral_flux_field;
  disort_atm_spectral_flux_field.resize(atm_disort_settings.freq_grid, atm_disort_settings.alt_grid);

  disort_subsurf_spectral_flux_field.resize(subsurf_disort_settings.freq_grid, subsurf_disort_settings.alt_grid);

  disort::main_data dis_atm, dis_subsurf;
  try {
    dis_atm = atm_disort_settings.init();
  } catch (std::exception& e) {
    throw std::runtime_error("Error in atmosphere disort settings:\n" + std::string(e.what()));
  }
  try {
    dis_subsurf = subsurf_disort_settings.init();
  } catch (std::exception& e) {
    throw std::runtime_error("Error in subsurface disort settings:\n" + std::string(e.what()));
  }

  String error;

#pragma omp parallel for if (arts_omp_parallel(static_cast<Size>(nv))) firstprivate(dis_atm, dis_subsurf)
  for (Index iv = 0; iv < nv; iv++) {
    try {
      atm_disort_settings.set(dis_atm, iv);
      subsurf_disort_settings.set(dis_subsurf, iv);

      const auto _ = disort::couple(dis_atm, dis_subsurf, tolerance, max_iterations, relaxation);

      level_fluxes(disort_atm_spectral_flux_field, iv, dis_atm);
      level_fluxes(disort_subsurf_spectral_flux_field, iv, dis_subsurf);
    } catch (const std::exception& e) {
#pragma omp critical
      if (error.empty()) error = e.what();
    }
  }

  if (error.size()) arts::user_error("Error occurred in disort:\n{}", error);

  spectral_flux_components_profile = disort_atm_spectral_flux_field.combine(disort_subsurf_spectral_flux_field);
}
ARTS_METHOD_ERROR_CATCH

////////////////////////////////////////////////////////////////////////
// Integrate functions
////////////////////////////////////////////////////////////////////////

void spectral_radFromDisort(StokvecVector&              spectral_rad,
                            const DisortRadiance&       disort_spectral_rad_field,
                            const PropagationPathPoint& ray_point) {
  using namespace lagrange_interp;
  using aa_cyc_t = cycler<0.0, 360.0>;

  ARTS_TIME_REPORT

  const auto& f_grid   = disort_spectral_rad_field.freq_grid;
  const auto& alt_grid = disort_spectral_rad_field.alt_grid;
  const auto& azi_grid = disort_spectral_rad_field.azi_grid;
  const auto& zen_grid = disort_spectral_rad_field.zen_grid;
  const auto& data     = disort_spectral_rad_field.data;

  const Size nf = f_grid.size();
  spectral_rad.resize(nf);

  if (nf == 0) return;

  if (alt_grid.size() < 2) arts::user_error("DISORT altitude grid must have at least two points");

  if (data.shape() != std::array{static_cast<Index>(nf),
                                 static_cast<Index>(alt_grid.size()),
                                 static_cast<Index>(azi_grid.size()),
                                 static_cast<Index>(zen_grid.size())})
    arts::user_error(
        "The DISORT radiance data must have one value per frequency, level, azimuth and zenith, [{}, {}, {}, {}], "
        "but have the shape {:B,}",
        nf,
        alt_grid.size(),
        azi_grid.size(),
        zen_grid.size(),
        data.shape());

  //! The data are at the levels of alt_grid; outside them, the nearest level is used
  const Numeric z     = ray_point.altitude();
  const bool    above = z >= alt_grid.front();
  const bool    below = z <= alt_grid.back();

  if (above or below) {
    std::visit(
        [&, idx = above ? 0 : alt_grid.size() - 1](auto&& aa, auto&& za) {
          std::transform(data.begin(), data.end(), spectral_rad.begin(), [&](auto&& d) {
            return Stokvec{interp(d[idx], aa, za)};
          });
        },
        variant_lag<aa_cyc_t>(azi_grid, ray_point.los[1]),
        variant_lag(zen_grid, ray_point.los[0]));
  } else {
    std::visit(
        [&](auto&& alt, auto&& aa, auto&& za) {
          std::transform(data.begin(), data.end(), spectral_rad.begin(), [&](auto&& d) {
            return Stokvec{interp(d, alt, aa, za)};
          });
        },
        variant_lag(std::span{alt_grid}, z),
        variant_lag<aa_cyc_t>(azi_grid, ray_point.los[1]),
        variant_lag(zen_grid, ray_point.los[0]));
  }
}

void disort_spectral_rad_fieldApplyUnit(DisortRadiance&                 disort_spectral_rad_field,
                                        const PropagationPathPoint&     ray_point,
                                        const SpectralRadianceUnitType& spectral_rad_transform_operator) try {
  ARTS_TIME_REPORT

  StokvecVector spectral_rad(disort_spectral_rad_field.freq_grid.size());
  StokvecMatrix spectral_rad_jac(0, disort_spectral_rad_field.freq_grid.size());

  const Index nv = disort_spectral_rad_field.data.nbooks();
  const Index np = disort_spectral_rad_field.data.npages();
  const Index nz = disort_spectral_rad_field.data.nrows();
  const Index nq = disort_spectral_rad_field.data.ncols();

  std::string error{};

#pragma omp parallel for if (arts_omp_parallel(static_cast<Size>(np * nz * nq))) collapse(3) \
    firstprivate(spectral_rad, spectral_rad_jac)
  for (Index i = 0; i < np; i++) {
    for (Index j = 0; j < nz; j++) {
      for (Index k = 0; k < nq; k++) {
        try {
          for (Index v = 0; v < nv; v++) { spectral_rad[v][0] = disort_spectral_rad_field.data[v, i, j, k]; }

          apply_spectral_radiance_unit(spectral_rad,
                                       spectral_rad_jac,
                                       disort_spectral_rad_field.freq_grid,
                                       ray_point,
                                       spectral_rad_transform_operator);

          for (Index v = 0; v < nv; v++) { disort_spectral_rad_field.data[v, i, j, k] = spectral_rad[v][0]; }
        } catch (std::exception& e) {
#pragma omp critical
          if (error.empty()) error = e.what();
        }
      }
    }
  }

  if (not error.empty()) arts::user_error(error);
}
ARTS_METHOD_ERROR_CATCH
