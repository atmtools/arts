#include "atm_path.h"

#include <arts_conversions.h>
#include <arts_omp.h>
#include <debug.h>
#include <nonstd.h>

#include <algorithm>
#include <vector>

#include "path_point.h"

ArrayOfAtmPoint &atm_path_resize(ArrayOfAtmPoint &atm_path, const ArrayOfPropagationPathPoint &ppath) {
  atm_path.resize(ppath.size());
  return atm_path;
}

namespace {
//! The coordinates of the atmosphere of the points, where a point that is not in the atmosphere takes its top
std::array<Vector, 3> atm_coordinates(const ArrayOfPropagationPathPoint &rad_path, const AtmField &atm) {
  auto [alt, lat, lon] = path::coordinates(rad_path);
  for (Size i = 0; i < rad_path.size(); i++) {
    if (not rad_path[i].has(PathPositionType::atm)) alt[i] = atm.top_of_atmosphere;
  }
  return {std::move(alt), std::move(lat), std::move(lon)};
}
}  // namespace

void forward_atm_path(ArrayOfAtmPoint &atm_path, const ArrayOfPropagationPathPoint &rad_path, const AtmField &atm) {
  const auto [alt, lat, lon] = atm_coordinates(rad_path, atm);

  try {
    atm_path = atm.at(alt, lat, lon);
  } catch (const std::exception &e) {
    arts::user_error("Error extracting the atmospheric points of a path of {} points:\n{}", rad_path.size(), e.what());
  }
}

void forward_atm_path(ArrayOfAtmPoint                   &atm_path,
                      ArrayOfArrayOfAtmKeyedFlatWeights &derivatives,
                      const ArrayOfPropagationPathPoint &rad_path,
                      const AtmField                    &atm,
                      std::span<const AtmKeyVal>         keys) {
  const auto [alt, lat, lon] = atm_coordinates(rad_path, atm);

  try {
    atm_path = atm.at(alt, lat, lon, derivatives, keys);
  } catch (const std::exception &e) {
    arts::user_error("Error extracting the atmospheric points of a path of {} points:\n{}", rad_path.size(), e.what());
  }
}

ArrayOfAtmPoint forward_atm_path(const ArrayOfPropagationPathPoint &rad_path, const AtmField &atm) {
  ArrayOfAtmPoint atm_path(rad_path.size());
  forward_atm_path(atm_path, rad_path, atm);
  return atm_path;
}

void forward_path_freq(AscendingGrid              &path_freq,
                       const AscendingGrid        &main_freq,
                       const PropagationPathPoint &rad_path,
                       const AtmPoint             &atm_path) {
  auto dot_prod = [&]() {
    const auto &[u, v, w] = atm_path.wind;
    const auto &[za, aa]  = rad_path.los;
    const auto f          = std::hypot(u, v, w);
    const auto za_f       = std::acos(w / f);
    const auto aa_f       = std::atan2(u, v);
    const auto za_p       = Conversion::deg2rad(180 - za);
    const auto aa_p       = Conversion::deg2rad(aa + 180);
    return f * ((f == 0) ? 1.0
                         : (std::cos(za_f) * std::cos(za_p) + std::sin(za_f) * std::sin(za_p) * std::cos(aa_f - aa_p)));
  };

  const Numeric fac = 1.0 - dot_prod() / Constant::speed_of_light;

  if (fac < 0 or nonstd::isnan(fac)) arts::user_error("Bad frequency scaling factor: {}", fac);

  Vector tmp = std::move(path_freq).rvec();
  stdr::transform(main_freq, tmp.begin(), [fac](const auto &f) { return fac * f; });
  path_freq = std::move(tmp);
}

void forward_path_freq(ArrayOfAscendingGrid              &path_freq,
                       const AscendingGrid               &main_freq,
                       const ArrayOfPropagationPathPoint &rad_path,
                       const ArrayOfAtmPoint             &atm_path) {
  if (arts_omp_in_parallel()) {
    for (Size ip = 0; ip < atm_path.size(); ip++) {
      forward_path_freq(path_freq[ip], main_freq, rad_path[ip], atm_path[ip]);
    }
  } else {
    String error{};
#pragma omp parallel for
    for (Size ip = 0; ip < atm_path.size(); ip++) {
      try {
        forward_path_freq(path_freq[ip], main_freq, rad_path[ip], atm_path[ip]);
      } catch (const std::exception &e) {
#pragma omp critical
        error = arts::format("{}\n", std::string_view(e.what()));
      }
    }

    if (not error.empty()) throw std::runtime_error(error);
  }
}

namespace {
void extract1D(ArrayOfAtmPoint &atm_path,
               const AtmField  &atm_field,
               const Vector    &z_grid,
               const Vector    &lat_grid,
               const Vector    &lon_grid) {
  const Size n = atm_path.size();

  if (n < 1) arts::user_error("Empty path");
  if (z_grid.size() != 1 and z_grid.size() != n)
    arts::user_error("The altitude grid must have 1 or {} (the path size) points, got {}", n, z_grid.size());
  if (lat_grid.size() != 1 and lat_grid.size() != n)
    arts::user_error("The latitude grid must have 1 or {} (the path size) points, got {}", n, lat_grid.size());
  if (lon_grid.size() != 1 and lon_grid.size() != n)
    arts::user_error("The longitude grid must have 1 or {} (the path size) points, got {}", n, lon_grid.size());

  // A grid of one point is the same at all points
  const auto all = [n](const Vector &x) { return x.size() > 1 ? x : Vector(n, x.front()); };

  atm_path = atm_field.at(all(z_grid), all(lat_grid), all(lon_grid));
}
}  // namespace

ArrayOfAtmPoint extract1D(const AtmField &atm_field,
                          const Vector   &z_grid,
                          const Vector   &lat_grid,
                          const Vector   &lon_grid) {
  const Index n = z_grid.size();
  const Index m = lat_grid.size();
  const Index l = lon_grid.size();

  ArrayOfAtmPoint atm_path(std::max({n, m, l}));

  extract1D(atm_path, atm_field, z_grid, lat_grid, lon_grid);

  return atm_path;
}
