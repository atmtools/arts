#include "rt4_arts.h"

#include <arts_conversions.h>
#include <debug.h>
#include <polradtran_arts.h>

#include <algorithm>
#include <cmath>
#include <memory>
#include <utility>
#include <vector>

namespace polradtran::rt4 {
namespace {
bool all_zero(const layer_optics& o) {
  const auto zero = [](Numeric x) { return x == 0.0; };
  return stdr::all_of(o.extinction | by_elem, zero) and stdr::all_of(o.absorption | by_elem, zero) and
         stdr::all_of(o.phase | by_elem, zero);
}
}  // namespace

layer_optics scattering_optics(const ArrayOfScatteringSpecies& scattering_species,
                               const AtmPoint&                 atm_point,
                               const AtmSpectralPoint&         atm_spectral_point,
                               Numeric                         frequency,
                               const Vector&                   mu,
                               Index                           nstokes) {
  const Index ns = nstokes;
  const Index n  = static_cast<Index>(mu.size());

  if (ns != 1 and ns != 2) arts::user_error("RT4 supports nstokes 1 ([I]) or 2 ([I, Q]), got {}", ns);
  if (n < 1) arts::user_error("RT4 needs at least one stream per hemisphere, got an empty mu");
  if (stdr::any_of(mu, [](Numeric x) { return not(x > 0.0 and x <= 1.0); }))
    arts::user_error("RT4 stream cosines mu must be in (0, 1]");
  if (not(frequency > 0.0)) arts::user_error("frequency must be positive, got {} Hz", frequency);

  layer_optics o{.extinction = Tensor4(2, n, ns, ns, 0.0),
                 .absorption = Tensor3(2, n, ns, 0.0),
                 .phase      = Tensor6(2, 2, n, n, ns, ns, 0.0)};
  if (scattering_species.species.empty()) return o;

  // The propagation zenith angles [deg] of the streams, ascending as ARTS's
  // angular grids must be: RT4's (h, mu_i) is entry stream[h * n + i].
  // Downward streams propagate toward the surface.
  std::vector<std::pair<Numeric, Index>> sorted(2 * n);
  for (Index i = 0; i < n; i++) {
    const Numeric theta  = Conversion::rad2deg(std::acos(mu[i]));
    sorted[down * n + i] = {180.0 - theta, down * n + i};
    sorted[up * n + i]   = {theta, up * n + i};
  }
  stdr::sort(sorted);
  Vector       za(2 * n);
  ArrayOfIndex stream(2 * n);
  for (Index j = 0; j < 2 * n; j++) {
    za[j]                    = sorted[j].first;
    stream[sorted[j].second] = j;
  }
  if (not ZenGrid::is_sorted(za)) arts::user_error("RT4 stream cosines mu must be distinct");

  const auto bulk = scattering_species.aro_fourier(atm_point, atm_spectral_point, Vector{frequency}, za, za, 0);
  if (not bulk.phase_matrix.has_value())
    arts::user_error(
        "RT4 needs the phase matrix of every scattering species; the bulk scattering properties have "
        "none");

  const auto& ext = bulk.extinction_matrix;
  const auto& abs = bulk.absorption_vector;
  const auto& pha = *bulk.phase_matrix;
  if (ext.extent(0) != 1 or abs.extent(0) != 1 or pha.extent(0) != 1)
    arts::user_error(
        "The bulk scattering properties must be at a single temperature; they have {}, {} and {} "
        "temperatures for the extinction, absorption and phase matrix",
        ext.extent(0),
        abs.extent(0),
        pha.extent(0));

  for (Index h = 0; h < 2; h++) {
    for (Index i = 0; i < n; i++) {
      const Index d = stream[h * n + i];
      for (Index s = 0; s < ns; s++) {
        o.extinction[h, i, s, s] = ext[0, 0, d].A();
        o.absorption[h, i, s]    = abs[0, 0, d].data[s];
      }
      if (ns > 1) o.extinction[h, i, 0, 1] = o.extinction[h, i, 1, 0] = ext[0, 0, d].B();
    }
  }

  // The azimuthal mean C_0 [t, f, za_inc, za_scat, m = 0, cosine]
  const Range stokes{0, ns};
  for (Index ho = 0; ho < 2; ho++) {
    for (Index hi = 0; hi < 2; hi++) {
      for (Index io = 0; io < n; io++) {
        for (Index ii = 0; ii < n; ii++) {
          const Index out = stream[ho * n + io], in = stream[hi * n + ii];
          o.phase[ho, hi, io, ii, joker, joker] = pha[0, 0, in, out, 0, 0].view()[stokes, stokes];
        }
      }
    }
  }
  return o;
}

problem problem_from_path(const ArrayOfPropagationPathPoint& ray_path,
                          const ArrayOfAtmPoint&             atm_path,
                          const AtmSpectralField&            atm_spectral_field,
                          const ArrayOfPropmatVector&        spectral_propmat_path,
                          const AscendingGrid&               freq_grid,
                          Index                              freq_index,
                          const ArrayOfScatteringSpecies&    scattering_species,
                          const path_settings&               settings,
                          const surface&                     ground,
                          Numeric                            surface_temperature,
                          Numeric                            sky_temperature) {
  path_layers layers = layers_from_path(ray_path, atm_path, spectral_propmat_path, freq_grid, freq_index);
  const Index nlev   = layers.height.size();
  const Index nlay   = nlev - 1;
  problem     p{.nstokes                 = settings.nstokes,
                .nmu                     = settings.nmu,
                .quad                    = settings.quad,
                .extra_mu                = settings.extra_mu,
                .max_delta_tau           = settings.max_delta_tau,
                .normalisation_tolerance = settings.normalisation_tolerance,
                .frequency               = layers.frequency,
                .height                  = std::move(layers.height),
                .temperature             = std::move(layers.temperature),
                .gas_extinction          = std::move(layers.gas_extinction),
                .optics                  = {},
                .layer_optics_index      = ArrayOfIndex(nlay, -1),
                .sky_temperature         = sky_temperature,
                .surface_temperature     = surface_temperature,
                .ground                  = ground};

  const auto q = get_quadrature(settings.nmu, settings.quad);
  Vector     mu(settings.nmu + static_cast<Index>(settings.extra_mu.size()));
  std::ranges::copy(q.mu, mu.begin());
  std::ranges::copy(settings.extra_mu, mu.begin() + settings.nmu);

  std::vector<layer_optics> level;
  level.reserve(nlev);
  // The spectral atmosphere at all levels at once
  const auto [alt, lat, lon] = path::coordinates(ray_path);
  const auto spectral        = atm_spectral_field.at(same_frequencies(nlev, Vector{p.frequency}), alt, lat, lon);
  for (Index i = 0; i < nlev; i++) {
    level.push_back(scattering_optics(scattering_species,
                                      atm_path[i],
                                      spectral[i],
                                      p.frequency,
                                      mu,
                                      settings.nstokes));
  }

  for (Index l = 0; l < nlay; l++) {
    layer_optics o  = level[l];
    o.extinction   += level[l + 1].extinction;
    o.absorption   += level[l + 1].absorption;
    o.phase        += level[l + 1].phase;
    o.extinction   *= 0.5;
    o.absorption   *= 0.5;
    o.phase        *= 0.5;
    if (all_zero(o)) continue;
    p.layer_optics_index[l] = static_cast<Index>(p.optics.size());
    p.optics.push_back(std::move(o));
  }
  return p;
}
}  // namespace polradtran::rt4
