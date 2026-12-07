#include <arts_conversions.h>
#include <arts_omp.h>
#include <disort.h>
#include <geodetic.h>
#include <lagrange_interp.h>
#include <physics_funcs.h>
#include <rtepack.h>
#include <spectral_radiance_unit.h>
#include <subsurface_methods.h>
#include <vdisort_arts.h>
#include <vdisort_settings.h>
#include <workspace.h>

#include <algorithm>
#include <functional>
#include <numeric>

/* The VDISORT counterparts of the DISORT solver methods (m_disort.cc), one for one, with Stokes vectors. */

void vdisort_spectral_rad_fieldCalc(VDisortRadiance&       vdisort_spectral_rad_field,
                                    ZenGriddedField1&      quadrature,
                                    const VDisortSettings& vdisort_settings,
                                    const AziGrid&         phis) try {
  ARTS_TIME_REPORT

  const Index nv    = vdisort_settings.frequency_count();
  const Index np    = vdisort_settings.layer_count();
  const Index nquad = vdisort_settings.quadrature_dimension;
  const Index nphi  = phis.size();

  vdisort::main_data dis = vdisort_settings.init();

  //! Supplementary outputs
  quadrature = vdisort_quadrature_weights(dis);

  //! Main output
  vdisort_spectral_rad_field.resize(
      vdisort_settings.freq_grid, vdisort_settings.alt_grid, phis, ZenGrid{quadrature.grid<0>()});

  // The propagation azimuths as VDISORT's
  Vector phi(nphi);
  for (Index p = 0; p < nphi; p++) phi[p] = vdisort_azimuth(phis[p]);

  //! The bottom of every layer, which are all levels but the first, and the first level, at zero optical depth
  Tensor4             u(np, nphi, nquad, 4);
  Tensor4             u_top(1, nphi, nquad, 4);
  const AscendingGrid tau_top{0.0};

  String error;
#pragma omp parallel for if (arts_omp_parallel(static_cast<Size>(nv))) firstprivate(dis, u, u_top)
  for (Index iv = 0; iv < nv; iv++) {
    try {
      vdisort_settings.set(dis, iv);
      dis.gridded_u(u, phi);
      dis.ungridded_u(u_top, tau_top, phi);
      for (Index p = 0; p < nphi; p++)
        for (Index i = 0; i < nquad; i++)
          vdisort_spectral_rad_field.data[iv, 0, p, i] =
              Stokvec{u_top[0, p, i, 0], u_top[0, p, i, 1], u_top[0, p, i, 2], u_top[0, p, i, 3]};
      for (Index l = 0; l < np; l++)
        for (Index p = 0; p < nphi; p++)
          for (Index i = 0; i < nquad; i++)
            vdisort_spectral_rad_field.data[iv, l + 1, p, i] =
                Stokvec{u[l, p, i, 0], u[l, p, i, 1], u[l, p, i, 2], u[l, p, i, 3]};
    } catch (const std::exception& e) {
#pragma omp critical
      if (error.empty()) error = e.what();
    }
  }

  vdisort_spectral_rad_field.sort(dis.mu());

  if (error.size()) arts::user_error("Error occurred in vdisort-spectral:\n{}", error);
}
ARTS_METHOD_ERROR_CATCH

void spectral_flux_components_profileVDisortCalc(FluxComponentsProfile& spectral_flux_components_profile,
                                                 const VDisortSettings& vdisort_settings) try {
  ARTS_TIME_REPORT

  const Index nv = vdisort_settings.frequency_count();

  spectral_flux_components_profile.resize(vdisort_settings.freq_grid, vdisort_settings.alt_grid);

  vdisort::main_data dis = vdisort_settings.init();

  //! gridded_flux gives the bottom of every layer, so the top level is evaluated by itself
  const Index         nl = spectral_flux_components_profile.alt_grid.size();
  const AscendingGrid tau_top{0.0};
  const Range         top{0, 1}, rest{1, nl - 1};

  String error;

#pragma omp parallel for if (arts_omp_parallel(static_cast<Size>(nv))) firstprivate(dis)
  for (Index iv = 0; iv < nv; iv++) {
    try {
      vdisort_settings.set(dis, iv);

      VectorView up           = spectral_flux_components_profile.up[iv];
      VectorView down_diffuse = spectral_flux_components_profile.down_diffuse[iv];
      VectorView down_direct  = spectral_flux_components_profile.down_direct[iv];
      VectorView dfdt         = spectral_flux_components_profile.dfdt[iv];

      dis.ungridded_flux(up[top], down_diffuse[top], down_direct[top], dfdt[top], tau_top);
      dis.gridded_flux(up[rest], down_diffuse[rest], down_direct[rest], dfdt[rest]);
    } catch (const std::exception& e) {
#pragma omp critical
      if (error.empty()) error = e.what();
    }
  }

  if (error.size()) arts::user_error("Error occurred in vdisort:\n{}", error);
}
ARTS_METHOD_ERROR_CATCH

void spectral_radFromVDisort(StokvecVector&              spectral_rad,
                             const VDisortRadiance&      vdisort_spectral_rad_field,
                             const PropagationPathPoint& ray_point) {
  using namespace lagrange_interp;
  using aa_cyc_t = cycler<0.0, 360.0>;

  ARTS_TIME_REPORT

  const auto& f_grid   = vdisort_spectral_rad_field.freq_grid;
  const auto& alt_grid = vdisort_spectral_rad_field.alt_grid;
  const auto& azi_grid = vdisort_spectral_rad_field.azi_grid;
  const auto& zen_grid = vdisort_spectral_rad_field.zen_grid;
  const auto& data     = vdisort_spectral_rad_field.data;

  const Size nf = f_grid.size();
  spectral_rad.resize(nf);

  if (nf == 0) return;

  if (alt_grid.size() < 2) arts::user_error("VDISORT altitude grid must have at least two points");

  if (data.shape() != std::array{static_cast<Index>(nf),
                                 static_cast<Index>(alt_grid.size()),
                                 static_cast<Index>(azi_grid.size()),
                                 static_cast<Index>(zen_grid.size())})
    arts::user_error(
        "The VDISORT radiance data must have one value per frequency, level, azimuth and zenith, [{}, {}, {}, {}], "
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

  // One Stokes component at a time, as spectral_radFromDisort interpolates I
  Tensor4 component(data.shape());
  for (Index s = 0; s < 4; s++) {
    for (Size i = 0; i < data.size(); i++) component.data_handle()[i] = data.data_handle()[i][s];

    if (above or below) {
      std::visit(
          [&, idx = above ? 0 : alt_grid.size() - 1](auto&& aa, auto&& za) {
            for (Size v = 0; v < nf; v++) spectral_rad[v][s] = interp(component[v, idx], aa, za);
          },
          variant_lag<aa_cyc_t>(azi_grid, ray_point.los[1]),
          variant_lag(zen_grid, ray_point.los[0]));
    } else {
      std::visit(
          [&](auto&& alt, auto&& aa, auto&& za) {
            for (Size v = 0; v < nf; v++) spectral_rad[v][s] = interp(component[v], alt, aa, za);
          },
          variant_lag(std::span{alt_grid}, z),
          variant_lag<aa_cyc_t>(azi_grid, ray_point.los[1]),
          variant_lag(zen_grid, ray_point.los[0]));
    }
  }
}

void vdisort_spectral_rad_fieldApplyUnit(VDisortRadiance&                vdisort_spectral_rad_field,
                                         const PropagationPathPoint&     ray_point,
                                         const SpectralRadianceUnitType& spectral_rad_transform_operator) try {
  ARTS_TIME_REPORT

  StokvecVector spectral_rad(vdisort_spectral_rad_field.freq_grid.size());
  StokvecMatrix spectral_rad_jac(0, vdisort_spectral_rad_field.freq_grid.size());

  const Index nv = vdisort_spectral_rad_field.data.nbooks();
  const Index np = vdisort_spectral_rad_field.data.npages();
  const Index nz = vdisort_spectral_rad_field.data.nrows();
  const Index nq = vdisort_spectral_rad_field.data.ncols();

  std::string error{};

#pragma omp parallel for if (arts_omp_parallel(static_cast<Size>(np * nz * nq))) collapse(3) \
    firstprivate(spectral_rad, spectral_rad_jac)
  for (Index i = 0; i < np; i++) {
    for (Index j = 0; j < nz; j++) {
      for (Index k = 0; k < nq; k++) {
        try {
          for (Index v = 0; v < nv; v++) spectral_rad[v] = vdisort_spectral_rad_field.data[v, i, j, k];

          apply_spectral_radiance_unit(spectral_rad,
                                       spectral_rad_jac,
                                       vdisort_spectral_rad_field.freq_grid,
                                       ray_point,
                                       spectral_rad_transform_operator);

          for (Index v = 0; v < nv; v++) vdisort_spectral_rad_field.data[v, i, j, k] = spectral_rad[v];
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

namespace {
//! A ray leaving a facet of the surface, and the ray from the sky that the facet reflects into it, in ENU
struct facet_view {
  //! The outward unit normal of the facet
  Vector3 normal;
  //! The propagation direction of the outgoing ray
  Vector3 k_out;
  //! The propagation direction of the ray from the sky that the facet reflects into the outgoing one
  Vector3 k_inc;
  //! The line of sight towards that sky
  Vector2 sky_los;
};

/** The facet at ray_point, with the normal of surf_field, seen along the line of sight of ray_point
 *
 * The normal of a surface point is the line of sight into the surface along it.
 */
facet_view facet(const SurfaceField& surf_field, const PropagationPathPoint& ray_point) {
  const Vector3 normal = -1.0 * los2enu(surf_field.at(ray_point.latitude(), ray_point.longitude()).normal);
  const Vector3 k_out  = los2enu(ray_point.los);
  const Numeric mu     = dot(normal, k_out);
  if (not(mu > 0.0))
    arts::user_error("The ray leaves the facet from below: the cosine between it and the facet normal is {}", mu);
  const Vector3 sky_direction = 2.0 * mu * normal - k_out;
  return {.normal = normal, .k_out = k_out, .k_inc = -1.0 * sky_direction, .sky_los = enu2los(sky_direction)};
}

//! The interface of a facet between vacuum and the subsurface below it, for the outgoing ray of the facet
struct facet_interface {
  //! The propagation direction within that the facet refracts into the outgoing ray, as a line of sight in the local
  //! east-north-up frame [deg]
  Vector2 within;
  //! The reflection of the sky into the outgoing ray
  rtepack::muelmat R;
  //! The transmission of the radiance within along the refracted direction into the outgoing ray
  rtepack::muelmat T;
};

/** The interface of the facet of view to a subsurface of the real refractive index nr
 *
 * The column below is layered horizontally, so the radiance within along the refracted direction is the column's at
 * its zenith angle from the local vertical, in the meridional basis of the direction.
 */
facet_interface interface_of(const facet_view& view, const Numeric nr) {
  const Vector3 k_in = rtepack::refracted_direction(view.k_out, view.normal, nr);
  if (not(k_in[2] > 0.0))
    arts::user_error(
        "The ray within the subsurface that the facet refracts into the outgoing ray propagates downward, "
        "the local vertical component of its direction is {}",
        k_in[2]);
  const auto [Rv, Rh] = fresnel(1.0, Complex{nr, 0.0}, Conversion::acosd(dot(view.normal, view.k_out)));
  return {.within = enu2los(k_in),
          .R      = rtepack::fresnel_reflectance_specular(Rv, Rh, view.k_inc, view.normal),
          .T      = rtepack::fresnel_transmittance_refracted(Rv, Rh, k_in, view.k_out, view.normal)};
}

//! The radiance of the sky that the facet reflects into the outgoing ray, with the sun if it is there
void reflected_sky(const Workspace&               ws,
                   StokvecVector&                 sky,
                   StokvecMatrix&                 sky_jac,
                   const facet_view&              view,
                   const AscendingGrid&           freq_grid,
                   const AtmField&                atm_field,
                   const SurfaceField&            surf_field,
                   const SubsurfaceField&         subsurf_field,
                   const AtmSpectralField&        atm_spectral_field,
                   const SurfaceSpectralField&    surf_spectral_field,
                   const SubsurfaceSpectralField& subsurf_spectral_field,
                   const JacobianTargets&         jac_targets,
                   const PropagationPathPoint&    ray_point,
                   const Agenda&                  spectral_rad_observer_agenda) {
  ArrayOfPropagationPathPoint sky_path;
  spectral_rad_observer_agendaExecute(ws,
                                      sky,
                                      sky_jac,
                                      sky_path,
                                      freq_grid,
                                      jac_targets,
                                      ray_point.pos,
                                      view.sky_los,
                                      atm_field,
                                      surf_field,
                                      subsurf_field,
                                      atm_spectral_field,
                                      surf_spectral_field,
                                      subsurf_spectral_field,
                                      spectral_rad_observer_agenda);
}

/** VDISORT's radiance within the subsurface towards the interface at frequency index iv
 *
 * The directions are those of the cosines mus to the local vertical, at VDISORT's azimuth phi.  It is VDISORT's
 * downward radiance at the interface, in ARTS's basis of the propagation direction.  The phase matrices of the layers
 * from VDISORT's streams into the user directions are made as VDisortSettings::set makes those between the streams.
 * The column has no azimuthal structure without a beam within, which it does not have yet, so phi is not exercised.
 */
StokvecVector inside_radiance(vdisort::main_data&    dis,
                              const VDisortSettings& vdisort_settings,
                              const Size             iv,
                              const Vector&          mus,
                              const Numeric          phi) {
  vdisort_settings.set(dis, iv);

  const Index NF = vdisort_settings.fourier_mode_dimension;
  const Index NL = vdisort_settings.layer_count();
  const Index NQ = vdisort_settings.quadrature_dimension;
  const Index L  = vdisort_settings.legendre_polynomial_dimension;
  const Index NU = mus.size();

  Vector user_mu(NU);
  for (Index u = 0; u < NU; u++) user_mu[u] = -mus[u];

  const Vector             streams{dis.mu()};
  rtepack::muelmat_tensor4 C(NF, NL, NU, NQ, rtepack::muelmat{0.0}), S = C;
  for (Index l = 0; l < NL; l++) {
    if (vdisort_settings.single_scattering_albedo[iv, l] == 0.0) continue;
    const auto optics = vdisort::legendre_fourier_optics(
        vdisort_settings.legendre_coefficients[iv, l, Range(0, L)], user_mu, streams, NF);
    for (Index m = 0; m < NF; m++) {
      for (Index u = 0; u < NU; u++) {
        for (Index i = 0; i < NQ; i++) {
          C[m, l, u, i] = optics.cosine[m, u, i];
          S[m, l, u, i] = optics.sine[m, u, i];
        }
      }
    }
  }

  vdisort::user_u_data data;
  dis.u_user(
      data, vdisort_settings.optical_thicknesses[iv, NL - 1], phi, user_mu, vdisort::combine_phase_matrices(C, S));
  return std::move(data.intensities);
}

//! The VDISORT settings of the column of the subsurface below ray_point, through the depths of depth_profile
VDisortSettings column_settings(const Workspace&            ws,
                                const AscendingGrid&        freq_grid,
                                const PropagationPathPoint& ray_point,
                                const DescendingGrid&       depth_profile,
                                const Index&                quadrature_dimension,
                                const Index&                fourier_mode_dimension,
                                const Index&                legendre_polynomial_dimension,
                                const Agenda&               subsurf_vdisort_settings_agenda) {
  ArrayOfPropagationPathPoint subsurf_path;
  ray_pathFromPointAndDepth(subsurf_path, ray_point, depth_profile);
  VDisortSettings vdisort_settings;
  subsurf_vdisort_settings_agendaExecute(ws,
                                         vdisort_settings,
                                         freq_grid,
                                         subsurf_path,
                                         quadrature_dimension,
                                         fourier_mode_dimension,
                                         legendre_polynomial_dimension,
                                         subsurf_vdisort_settings_agenda);
  return vdisort_settings;
}
}  // namespace

void spectral_radSubsurfaceVDisort(const Workspace&               ws,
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
                                   const Index&                   quadrature_dimension,
                                   const Index&                   fourier_mode_dimension,
                                   const Index&                   legendre_polynomial_dimension,
                                   const Agenda&                  spectral_rad_observer_agenda,
                                   const Agenda&                  subsurf_vdisort_settings_agenda,
                                   const DescendingGrid&          depth_profile) try {
  ARTS_TIME_REPORT

  const Size       nf   = freq_grid.size();
  const facet_view view = facet(surf_field, ray_point);

  StokvecVector sky;
  StokvecMatrix sky_jac;
  reflected_sky(ws,
                sky,
                sky_jac,
                view,
                freq_grid,
                atm_field,
                surf_field,
                subsurf_field,
                atm_spectral_field,
                surf_spectral_field,
                subsurf_spectral_field,
                jac_targets,
                ray_point,
                spectral_rad_observer_agenda);

  const VDisortSettings vdisort_settings = column_settings(ws,
                                                           freq_grid,
                                                           ray_point,
                                                           depth_profile,
                                                           quadrature_dimension,
                                                           fourier_mode_dimension,
                                                           legendre_polynomial_dimension,
                                                           subsurf_vdisort_settings_agenda);

  const ComplexVector n = subsurface_refractive_index(
      subsurface_spectral_point(subsurf_spectral_field, surf_field, freq_grid, ray_point), nf);

  spectral_rad.resize(nf);
  spectral_rad_jac.resize(jac_targets.x_size(), nf);

  vdisort::main_data dis = vdisort_settings.init();

  String error;
#pragma omp parallel for if (arts_omp_parallel(static_cast<Size>(nf))) firstprivate(dis)
  for (Size iv = 0; iv < nf; iv++) {
    try {
      const facet_interface interface = interface_of(view, n[iv].real());
      const Stokvec         inside    = inside_radiance(dis,
                                                        vdisort_settings,
                                                        iv,
                                                        Vector{Conversion::cosd(interface.within[0])},
                                                        vdisort_azimuth(interface.within[1]))[0];
      spectral_rad[iv]                = interface.R * sky[iv] + interface.T * inside;
      for (Index ix = 0; ix < spectral_rad_jac.nrows(); ix++) spectral_rad_jac[ix, iv] = interface.R * sky_jac[ix, iv];
    } catch (const std::exception& e) {
#pragma omp critical
      if (error.empty()) error = e.what();
    }
  }

  if (error.size()) arts::user_error("Error in the subsurface radiance:\n{}", error);
}
ARTS_METHOD_ERROR_CATCH

namespace {
//! The surface point of the column at (lat, lon), at the elevation of surf_field there
PropagationPathPoint column_point(const SurfaceField& surf_field, const Numeric lat, const Numeric lon) {
  return {.pos_type = PathPositionType::surface,
          .los_type = PathPositionType::surface,
          .pos      = {surf_field.single_value(SurfaceKey::h, lat, lon), lat, lon},
          .los      = {180.0, 0.0}};
}

/** The nodes of the columns whose settings use each element of data, the element's derivatives' columns
 *
 * The settings of a column read the subsurface fields at its levels, the depths of depth_profile below the
 * surface, see subsurf_profileFromPath and subsurface_spectral_profile.  weights_at(weights, depth, lat, lon) gives
 * the weights of data at all levels of all columns at once, one list each, the levels of a column consecutive.
 */
std::vector<std::vector<Size>> using_nodes(const Size            data_size,
                                           const LatGrid&        lat_grid,
                                           const LonGrid&        lon_grid,
                                           const DescendingGrid& depth_profile,
                                           const auto&           weights_at) {
  const Size nd = depth_profile.size(), nnode = lat_grid.size() * lon_grid.size();

  Vector depth(nnode * nd), lat(nnode * nd), lon(nnode * nd);
  for (Size i = 0; i < lat_grid.size(); i++) {
    for (Size j = 0; j < lon_grid.size(); j++) {
      for (Size d = 0; d < nd; d++) {
        const Size p = (i * lon_grid.size() + j) * nd + d;
        depth[p]     = depth_profile[d];
        lat[p]       = lat_grid[i];
        lon[p]       = lon_grid[j];
      }
    }
  }

  std::vector<FlatWeights> weights;
  weights_at(weights, depth, lat, lon);

  std::vector<std::vector<Size>> nodes(data_size);
  for (Size node = 0; node < nnode; node++) {
    for (Size d = 0; d < nd; d++) {
      for (const auto& [k, w] : weights[node * nd + d]) {
        auto& list = nodes[static_cast<Size>(k)];
        if (w != 0.0 and (list.empty() or list.back() != node)) list.push_back(node);
      }
    }
  }
  return nodes;
}
}  // namespace

void subsurf_spectral_rad_fieldVDisort(const Workspace&               ws,
                                       GriddedSpectralField6&         subsurf_spectral_rad_field,
                                       ArrayOfGriddedSpectralField6&  subsurf_spectral_rad_field_jac,
                                       const AscendingGrid&           freq_grid,
                                       const JacobianTargets&         jac_targets,
                                       const SurfaceField&            surf_field,
                                       const SubsurfaceField&         subsurf_field,
                                       const SubsurfaceSpectralField& subsurf_spectral_field,
                                       const LatGrid&                 lat_grid,
                                       const LonGrid&                 lon_grid,
                                       const ZenGrid&                 zen_grid,
                                       const Index&                   quadrature_dimension,
                                       const Index&                   fourier_mode_dimension,
                                       const Index&                   legendre_polynomial_dimension,
                                       const Agenda&                  subsurf_vdisort_settings_agenda,
                                       const AziGrid&                 azi_grid,
                                       const DescendingGrid&          depth_profile) try {
  ARTS_TIME_REPORT

  if (zen_grid.empty() or not(zen_grid.back() < 90.0))
    arts::user_error(
        "The radiance within propagates towards the interface, so the zenith angles must be below 90 deg, "
        "got {:B,}",
        zen_grid);
  if (azi_grid.empty()) arts::user_error("The azimuth grid of the radiance within must not be empty");

  // The settings agenda reads the subsurface fields from the workspace, so the columns are solved in a workspace that
  // shares all of ws but these fields, which are copies of the inputs that the derivatives perturb
  Workspace local = ws;
  local.set("surf_field", surf_field);
  local.set("subsurf_field", subsurf_field);
  local.set("subsurf_spectral_field", subsurf_spectral_field);
  SubsurfaceField&         subsurf  = local.get<SubsurfaceField>("subsurf_field");
  SubsurfaceSpectralField& spectral = local.get<SubsurfaceSpectralField>("subsurf_spectral_field");

  for (const auto& target : jac_targets.subsurf) {
    if (target.manual)
      arts::user_error("The subsurface target {} is manual, but the subsurface radiance field has its derivatives",
                       target.type);
  }
  for (const auto& target : jac_targets.subsurf_spectral) {
    if (target.manual)
      arts::user_error(
          "The spectral subsurface target {} is manual, but the subsurface radiance field has its derivatives",
          target.type);
  }

  const Size nlat = lat_grid.size(), nlon = lon_grid.size(), nza = zen_grid.size(), naa = azi_grid.size();
  const Size nf = freq_grid.size();

  Vector mus(nza), phis(naa);
  for (Size iz = 0; iz < nza; iz++) mus[iz] = Conversion::cosd(zen_grid[iz]);
  for (Size ia = 0; ia < naa; ia++) phis[ia] = vdisort_azimuth(azi_grid[ia]);

  subsurf_spectral_rad_field = GriddedSpectralField6{
      .data_name  = "subsurf_spectral_rad_field",
      .data       = StokvecTensor6(1, nlat, nlon, nza, naa, nf, Stokvec{0.0, 0.0, 0.0, 0.0}),
      .grid_names = {"Depth", "Latitude", "Longitude", "Zenith angle", "Azimuth angle", "Frequency"},
      .grids      = {AscendingGrid{0.0}, lat_grid, lon_grid, zen_grid, azi_grid, freq_grid}};
  subsurf_spectral_rad_field_jac = ArrayOfGriddedSpectralField6(jac_targets.x_size(), subsurf_spectral_rad_field);

  //! The column of a node, solved in the workspace w, whose subsurface fields the settings agenda reads
  const auto column = [&](const Workspace& w, const Size node) {
    const VDisortSettings settings =
        column_settings(w,
                        freq_grid,
                        column_point(surf_field, lat_grid[node / nlon], lon_grid[node % nlon]),
                        depth_profile,
                        quadrature_dimension,
                        fourier_mode_dimension,
                        legendre_polynomial_dimension,
                        subsurf_vdisort_settings_agenda);
    vdisort::main_data dis = settings.init();
    StokvecTensor3     out(nza, naa, nf);
    for (Size iv = 0; iv < nf; iv++) {
      for (Size ia = 0; ia < naa; ia++) out[joker, ia, iv] = inside_radiance(dis, settings, iv, mus, phis[ia]);
    }
    return out;
  };

  const auto failed = [&](String& error, const Size node, const std::exception& e) {
#pragma omp critical
    if (error.empty())
      error = arts::format(
          "The column at latitude {} and longitude {}:\n{}", lat_grid[node / nlon], lon_grid[node % nlon], e.what());
  };

  std::vector<StokvecTensor3> columns(nlat * nlon);
  String                      error;
#pragma omp parallel for if (arts_omp_parallel(columns.size())) schedule(dynamic)
  for (Size node = 0; node < columns.size(); node++) {
    try {
      columns[node] = column(local, node);
    } catch (const std::exception& e) { failed(error, node, e); }
  }
  if (not error.empty()) arts::user_error("{}", error);
  for (Size node = 0; node < columns.size(); node++) {
    subsurf_spectral_rad_field.data[0, node / nlon, node % nlon] = columns[node];
  }

  /* The derivatives, as tasks of an element of a target and some of the columns that use it, so that the tasks are
     many and short enough to share among the threads.  The data are the views of the element's field in a pair of
     subsurface fields: of the target and of the targets that overlap it, which share its model state. */
  struct derivative_task {
    std::function<std::vector<VectorView>(SubsurfaceField&, SubsurfaceSpectralField&)> data;

    Size              k;
    Size              x;
    Numeric           d;
    std::vector<Size> nodes;
  };
  constexpr Size               columns_per_task = 8;
  std::vector<derivative_task> tasks;
  const auto add = [&](const auto& data, const Size k, const Size x, const Numeric d, const std::vector<Size>& nodes) {
    for (Size i = 0; i < nodes.size(); i += columns_per_task) {
      tasks.push_back({.data  = data,
                       .k     = k,
                       .x     = x,
                       .d     = d,
                       .nodes = {nodes.begin() + i, nodes.begin() + std::min(i + columns_per_task, nodes.size())}});
    }
  };

  for (const auto& target : jac_targets.subsurf) {
    if (Jacobian::is_overlap(target)) continue;

    std::vector<SubsurfaceKeyVal> keys{target.type};
    for (const auto& other : jac_targets.subsurf) {
      if (other.overlap and other.overlap_key == target.type) keys.push_back(other.type);
    }

    std::vector<std::vector<std::vector<Size>>> uses;
    for (const auto& key : keys) {
      uses.push_back(using_nodes(
          subsurf[key].flat_view().size(),
          lat_grid,
          lon_grid,
          depth_profile,
          [&](auto& w, ConstVectorView alt, ConstVectorView lat, ConstVectorView lon) {
            subsurf[key].flat_weight(w, alt, lat, lon);
          }));
    }

    const auto data = [keys](SubsurfaceField& field, SubsurfaceSpectralField&) {
      std::vector<VectorView> out;
      for (const auto& key : keys) out.push_back(field[key].flat_view());
      return out;
    };
    for (Size k = 0; k < target.x_size; k++) {
      std::vector<Size> nodes;
      for (const auto& use : uses) nodes.insert(nodes.end(), use[k].begin(), use[k].end());
      std::ranges::sort(nodes);
      nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
      add(data, k, target.x_start + k, target.d, nodes);
    }
  }

  for (const auto& target : jac_targets.subsurf_spectral) {
    const std::vector<std::vector<Size>> uses = using_nodes(spectral[target.type].flat_view().size(),
                                                            lat_grid,
                                                            lon_grid,
                                                            depth_profile,
                                                            [&](auto&           w,
                                                                ConstVectorView alt,
                                                                ConstVectorView lat,
                                                                ConstVectorView lon) {
                                                              // The settings use all frequencies, so the weights are
                                                              // those at any of them
                                                              std::vector<FlatWeights> wf;
                                                              w.assign(alt.size(), {});
                                                              for (const Numeric f : freq_grid) {
                                                                spectral[target.type].flat_weight(
                                                                    wf, Vector(alt.size(), f), alt, lat, lon);
                                                                for (Size p = 0; p < alt.size(); p++)
                                                                  w[p].insert(w[p].end(), wf[p].begin(), wf[p].end());
                                                              }
                                                            });

    const auto data = [key = target.type](SubsurfaceField&, SubsurfaceSpectralField& field) {
      return std::vector<VectorView>{field[key].flat_view()};
    };
    for (Size k = 0; k < target.x_size; k++) add(data, k, target.x_start + k, target.d, uses[k]);
  }

#pragma omp parallel if (arts_omp_parallel(tasks.size()))
  {
    // Each thread perturbs its own copies of the subsurface fields, in a workspace that shares all else
    Workspace mine = local;
    mine.set("subsurf_field", subsurf_field);
    mine.set("subsurf_spectral_field", subsurf_spectral_field);
    SubsurfaceField&         my_subsurf  = mine.get<SubsurfaceField>("subsurf_field");
    SubsurfaceSpectralField& my_spectral = mine.get<SubsurfaceSpectralField>("subsurf_spectral_field");

#pragma omp for schedule(dynamic)
    for (Size it = 0; it < tasks.size(); it++) {
      const derivative_task& task = tasks[it];
      Size                   node = task.nodes.front();
      try {
        std::vector<VectorView> data = task.data(my_subsurf, my_spectral);
        std::vector<Numeric>    original(data.size());
        for (Size i = 0; i < data.size(); i++) {
          original[i]      = data[i][task.k];
          data[i][task.k] += task.d;
        }

        StokvecTensor6& jac = subsurf_spectral_rad_field_jac[task.x].data;
        for (const Size n : task.nodes) {
          node                           = n;
          const StokvecTensor3 perturbed = column(mine, node);
          for (Size iz = 0; iz < nza; iz++) {
            for (Size ia = 0; ia < naa; ia++) {
              for (Size iv = 0; iv < nf; iv++) {
                jac[0, node / nlon, node % nlon, iz, ia, iv] =
                    (perturbed[iz, ia, iv] - columns[node][iz, ia, iv]) / task.d;
              }
            }
          }
        }

        for (Size i = 0; i < data.size(); i++) data[i][task.k] = original[i];
      } catch (const std::exception& e) { failed(error, node, e); }
    }
  }
  if (not error.empty()) arts::user_error("{}", error);
}
ARTS_METHOD_ERROR_CATCH

namespace {
//! The interpolation of a subsurface spectral radiance field at a horizontal position and a direction within
struct field_point {
  lagrange_interp::lag_t<-1>                                      lat;
  lagrange_interp::lag_t<-1, lagrange_interp::loncross>           lon;
  lagrange_interp::lag_t<-1>                                      zen;
  lagrange_interp::lag_t<-1, lagrange_interp::cycler<0.0, 360.0>> azi;

  //! The radiance of field at frequency index iv
  [[nodiscard]] Stokvec operator()(const GriddedSpectralField6& field, const Size iv) const {
    Stokvec out{0.0, 0.0, 0.0, 0.0};
    for (Size i = 0; i < lat.data.size(); i++) {
      for (Size j = 0; j < lon.data.size(); j++) {
        for (Size z = 0; z < zen.data.size(); z++) {
          for (Size a = 0; a < azi.data.size(); a++) {
            const Numeric w = lat.data[i] * lon.data[j] * zen.data[z] * azi.data[a];
            if (w != 0.0) out += w * field.data[0, lat.indx[i], lon.indx[j], zen.indx[z], azi.indx[a], iv];
          }
        }
      }
    }
    return out;
  }
};

//! The coordinate x within the grid, or an error naming it; any coordinate is in a grid of one point
void check_inside(const auto& grid, const Numeric x, std::string_view coordinate) {
  if (grid.size() > 1 and not(x >= grid.front() and x <= grid.back()))
    arts::user_error("The {} {} is outside the grid [{}, {}] of the subsurface spectral radiance field",
                     coordinate,
                     x,
                     grid.front(),
                     grid.back());
}

/** The interpolation of field at (lat, lon) along the direction within los
 *
 * Linear in latitude, longitude and zenith, which throw outside their grids, and cyclically linear in azimuth; it is
 * constant along a grid of one point.  A longitude grid that goes around the planet, its gap across +-180 degrees no
 * wider than its widest step, is cyclic too.
 */
field_point locate(const GriddedSpectralField6& field, const Numeric lat, Numeric lon, const Vector2& los) {
  const auto& lat_grid = field.grid<1>();
  const auto& lon_grid = field.grid<2>();
  const auto& zen_grid = field.grid<3>();
  const auto& azi_grid = field.grid<4>();

  // The longitude as it is within the grid, else moved by whole turns to at or above the first of the grid
  if (not lon_grid.empty() and not(lon >= lon_grid.front() and lon <= lon_grid.back()))
    lon = lon_grid.front() + std::fmod(std::fmod(lon - lon_grid.front(), 360.0) + 360.0, 360.0);
  const Numeric azi = std::fmod(std::fmod(los[1], 360.0) + 360.0, 360.0);

  Numeric widest = 0.0;
  for (Size i = 1; i < lon_grid.size(); i++) widest = std::max(widest, lon_grid[i] - lon_grid[i - 1]);
  const bool around = lon_grid.size() > 1 and lon_grid.front() + 360.0 - lon_grid.back() <= widest;

  check_inside(lat_grid, lat, "latitude");
  if (not around) check_inside(lon_grid, lon, "longitude");
  check_inside(zen_grid, los[0], "zenith angle of the direction within");

  const auto order = [](const auto& grid) -> Size { return grid.size() > 1 ? 1 : 0; };
  return {.lat = lat_grid.template lag<lagrange_interp::grid_identity>(lat, order(lat_grid)),
          .lon = lon_grid.template lag<lagrange_interp::loncross>(lon, order(lon_grid)),
          .zen = zen_grid.template lag<lagrange_interp::grid_identity>(los[0], order(zen_grid)),
          .azi = azi_grid.template lag<lagrange_interp::cycler<0.0, 360.0>>(azi, order(azi_grid))};
}
}  // namespace

void spectral_radSubsurfaceFromField(const Workspace&                    ws,
                                     StokvecVector&                      spectral_rad,
                                     StokvecMatrix&                      spectral_rad_jac,
                                     const AscendingGrid&                freq_grid,
                                     const AtmField&                     atm_field,
                                     const SurfaceField&                 surf_field,
                                     const SubsurfaceField&              subsurf_field,
                                     const AtmSpectralField&             atm_spectral_field,
                                     const SurfaceSpectralField&         surf_spectral_field,
                                     const SubsurfaceSpectralField&      subsurf_spectral_field,
                                     const JacobianTargets&              jac_targets,
                                     const PropagationPathPoint&         ray_point,
                                     const Agenda&                       spectral_rad_observer_agenda,
                                     const GriddedSpectralField6&        subsurf_spectral_rad_field,
                                     const ArrayOfGriddedSpectralField6& subsurf_spectral_rad_field_jac) try {
  ARTS_TIME_REPORT

  const Size nf = freq_grid.size();
  const Size nx = jac_targets.x_size();

  if (not std::ranges::equal(subsurf_spectral_rad_field.grid<5>(), freq_grid))
    arts::user_error(
        "The subsurface spectral radiance field is at the frequencies {:B,}, but the radiance is wanted at {:B,}",
        subsurf_spectral_rad_field.grid<5>(),
        freq_grid);
  if (subsurf_spectral_rad_field.grid<0>().size() != 1)
    arts::user_error("The subsurface spectral radiance field must have the single depth of the interface, it has {:B,}",
                     subsurf_spectral_rad_field.grid<0>());
  if (subsurf_spectral_rad_field_jac.size() < nx)
    arts::user_error(
        "The subsurface spectral radiance field has the derivatives by {} model state elements, but there are {}",
        subsurf_spectral_rad_field_jac.size(),
        nx);

  const facet_view view = facet(surf_field, ray_point);

  StokvecVector sky;
  StokvecMatrix sky_jac;
  reflected_sky(ws,
                sky,
                sky_jac,
                view,
                freq_grid,
                atm_field,
                surf_field,
                subsurf_field,
                atm_spectral_field,
                surf_spectral_field,
                subsurf_spectral_field,
                jac_targets,
                ray_point,
                spectral_rad_observer_agenda);

  const Numeric                 lat   = ray_point.latitude();
  const Numeric                 lon   = ray_point.longitude();
  const Numeric                 depth = ray_point.altitude() - surf_field.single_value(SurfaceKey::h, lat, lon);
  const SubsurfaceSpectralPoint point =
      subsurface_spectral_point(subsurf_spectral_field, surf_field, freq_grid, ray_point);
  const ComplexVector n = subsurface_refractive_index(point, nf);

  spectral_rad.resize(nf);
  spectral_rad_jac.resize(nx, nf);

  for (Size iv = 0; iv < nf; iv++) {
    const facet_interface interface = interface_of(view, n[iv].real());
    const field_point     at        = locate(subsurf_spectral_rad_field, lat, lon, interface.within);
    spectral_rad[iv]                = interface.R * sky[iv] + interface.T * at(subsurf_spectral_rad_field, iv);

    for (Size ix = 0; ix < nx; ix++) {
      spectral_rad_jac[ix, iv] =
          interface.R * sky_jac[ix, iv] + interface.T * at(subsurf_spectral_rad_field_jac[ix], iv);
    }
  }

  if (nx == 0) return;

  // The refractive index of the interface also refracts the ray and sets its Fresnel coefficients.  The derivatives
  // of these by the refractive index and the loss tangent at the interface are by perturbing them by the targets' d,
  // and map to the state by the weights of the spectral subsurface field there.
  const SubsurfaceSpectralPropertyTag refractive_index{"refractive index"}, loss_tangent{"loss tangent"};

  // The weights at every frequency at once, the point once for each
  std::vector<FlatWeights> frequency_weights;
  for (const auto& target : jac_targets.subsurf_spectral) {
    if (target.type != refractive_index and target.type != loss_tangent) continue;

    subsurf_spectral_field[target.type].flat_weight(
        frequency_weights, freq_grid, Vector(nf, depth), Vector(nf, lat), Vector(nf, lon));
    for (Size iv = 0; iv < nf; iv++) {
      Numeric nprime                                     = point[refractive_index][iv];
      Numeric tand                                       = point[loss_tangent][iv];
      (target.type == refractive_index ? nprime : tand) += target.d;

      const facet_interface interface = interface_of(view, dielectric_refractive_index(nprime, tand).real());
      const Stokvec         inside =
          locate(subsurf_spectral_rad_field, lat, lon, interface.within)(subsurf_spectral_rad_field, iv);
      const Stokvec dy = (interface.R * sky[iv] + interface.T * inside - spectral_rad[iv]) / target.d;

      for (const auto& [j, w] : frequency_weights[iv]) spectral_rad_jac[target.x_start + j, iv] += w * dy;
    }
  }
}
ARTS_METHOD_ERROR_CATCH
