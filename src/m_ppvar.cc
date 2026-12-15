#include <array_algo.h>
#include <arts_conversions.h>
#include <arts_omp.h>
#include <atm_path.h>
#include <debug.h>
#include <jacobian.h>
#include <path_point.h>
#include <rtepack.h>
#include <surf.h>
#include <workspace.h>

#include <stdexcept>

void ray_path_zeeman_magnetic_fieldFromPath(ArrayOfVector3                    &ray_path_zeeman_magnetic_field,
                                            const ArrayOfPropagationPathPoint &ray_path,
                                            const ArrayOfAtmPoint             &atm_path) try {
  ARTS_TIME_REPORT

  const Size np = atm_path.size();

  ray_path_zeeman_magnetic_field.resize(np);

  std::transform(ray_path.begin(),
                 ray_path.end(),
                 atm_path.begin(),
                 ray_path_zeeman_magnetic_field.begin(),
                 [](const auto &p, const auto &a) -> Vector3 {
                   using Conversion::rad2deg;
                   const auto zz = lbl::zeeman::magnetic_angles(a.mag, p.los);
                   return {zz.H, rad2deg(zz.theta()), rad2deg(zz.eta())};
                 });
}
ARTS_METHOD_ERROR_CATCH

void atm_pathFromPath(ArrayOfAtmPoint                   &atm_path,
                      const ArrayOfPropagationPathPoint &ray_path,
                      const AtmField                    &atm_field) try {
  ARTS_TIME_REPORT

  forward_atm_path(atm_path_resize(atm_path, ray_path), ray_path, atm_field);

  for (auto &p : atm_path) p.check();
}
ARTS_METHOD_ERROR_CATCH

void atm_pathFromPathWithDerivatives(ArrayOfAtmPoint                   &atm_path,
                                     Sparse                            &atm_path_derivatives,
                                     const ArrayOfPropagationPathPoint &ray_path,
                                     const AtmField                    &atm_field,
                                     const JacobianTargets             &jac_targets) try {
  ARTS_TIME_REPORT

  const std::vector<AtmKeyVal> keys{std::from_range, jac_targets.atm | stdv::transform(&Jacobian::AtmTarget::type)};

  ArrayOfArrayOfAtmKeyedFlatWeights derivatives;
  forward_atm_path(atm_path_resize(atm_path, ray_path), derivatives, ray_path, atm_field, keys);

  for (auto &p : atm_path) p.check();

  //! The target whose state a stored value of the key is part of, or nullptr if it is not retrieved
  const auto state_target = [&atm = jac_targets.atm](const AtmKeyVal &key) -> const Jacobian::AtmTarget * {
    const auto it = stdr::find(atm, key, &Jacobian::AtmTarget::type);
    return it == atm.end() ? nullptr : &*it;
  };

  //! Element [x, ip * nt + it] is the derivative of the value of target it at point ip by element x of the state
  const Size           np = ray_path.size();
  const Size           nt = jac_targets.target_count();
  ArrayOfIndex         state, point_target;
  std::vector<Numeric> weights;
  for (Size k = 0; k < keys.size(); k++) {
    const Size it = jac_targets.atm[k].target_pos;
    for (Size ip = 0; ip < np; ip++) {
      for (const auto &[key, index, weight] : derivatives[k][ip]) {
        if (weight == 0.0) continue;

        const Jacobian::AtmTarget *target = state_target(key);
        if (target == nullptr) continue;

        if (index < 0 or static_cast<Size>(index) >= target->x_size)
          arts::user_error("A derivative of {} is with respect to stored value {} of {}, which has {} stored values",
                           keys[k],
                           index,
                           key,
                           target->x_size);

        state.push_back(target->x_start + index);
        point_target.push_back(ip * nt + it);
        weights.push_back(weight);
      }
    }
  }

  atm_path_derivatives = Sparse(jac_targets.x_size(), np * nt);
  atm_path_derivatives.insert_elements(weights.size(), state, point_target, Vector{std::move(weights)});
}
ARTS_METHOD_ERROR_CATCH

void freq_grid_pathFromPath(ArrayOfAscendingGrid              &freq_grid_path,
                            ArrayOfVector3                    &freq_wind_shift_jac_path,
                            const AscendingGrid               &freq_grid,
                            const ArrayOfPropagationPathPoint &ray_path,
                            const ArrayOfAtmPoint             &atm_path) try {
  ARTS_TIME_REPORT

  std::string error;

  freq_grid_path.resize(ray_path.size());
  freq_wind_shift_jac_path.resize(ray_path.size());

#pragma omp parallel for if (not arts_omp_in_parallel())
  for (Size ip = 0; ip < ray_path.size(); ip++) {
    try {
      freq_gridWindShift(freq_grid_path[ip] = freq_grid, freq_wind_shift_jac_path[ip], atm_path[ip], ray_path[ip]);
    } catch (std::exception &e) {
#pragma omp critical
      error = e.what();
    }
  }

  if (not error.empty()) throw std::runtime_error(error);
}
ARTS_METHOD_ERROR_CATCH
