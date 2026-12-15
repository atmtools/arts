#include <arts_omp.h>
#include <atm_field.h>
#include <enumsSurfaceKey.h>
#include <path_point.h>
#include <workspace.h>

#include <algorithm>

void ray_pathInit(ArrayOfPropagationPathPoint& ray_path,
                  const AtmField&              atm_field,
                  const SurfaceField&          surf_field,
                  const Vector3&               pos,
                  const Vector2&               los,
                  const Index&                 as_sensor) {
  ARTS_TIME_REPORT

  if (any_nan(pos) or any_nan(los))
    arts::user_error(R"(There are NAN in the pos or los vector:
pos:      {:B,}
los:      {:B,}
)",
                     pos,
                     los);

  ray_path.resize(1);
  ray_path[0] = path::init(pos, los, atm_field, surf_field, static_cast<bool>(as_sensor));
}

void ray_pathRemoveNearby(ArrayOfPropagationPathPoint& ray_path,
                          const SurfaceField&          surf_field,
                          const Numeric&               min_dist,
                          const Index&                 first) {
  ARTS_TIME_REPORT

  path::erase_closeby(ray_path, surf_field, min_dist, first);
}

void ray_pathSetGeometricExtremes(ArrayOfPropagationPathPoint& ray_path,
                                  const AtmField&              atm_field,
                                  const SurfaceField&          surf_field,
                                  const Numeric&               surf_search_accuracy,
                                  const Index&                 surf_safe_search) {
  ARTS_TIME_REPORT

  path::set_geometric_extremes(
      ray_path, atm_field, surf_field, surf_search_accuracy, static_cast<bool>(surf_safe_search));
}

void ray_pathRemoveNonGeometricGridCrossings(ArrayOfPropagationPathPoint& ray_path,
                                             const AtmField&              atm_field,
                                             const AtmKey&                atm_key) {
  ARTS_TIME_REPORT

  const auto& data = atm_field[atm_key];
  if (not std::holds_alternative<GeodeticField3>(data.data))
    arts::user_error("The data for key {} is not a GeodeticField3", atm_key);
  const auto& field = std::get<GeodeticField3>(data.data);
  const auto& alt   = field.grid<0>();
  const auto& lat   = field.grid<1>();
  const auto& lon   = field.grid<2>();

  std::erase_if(ray_path, [&alt, &lat, &lon](auto& p) {
    return not(stdr::contains(alt, p.altitude()) or stdr::contains(lat, p.latitude()) or
               stdr::contains(lon, p.longitude()));
  });
}

void ray_pathAddGeometricGridCrossings(ArrayOfPropagationPathPoint& ray_path,
                                       const AtmField&              atm_field,
                                       const SurfaceField&          surf_field,
                                       const AtmKey&                atm_key) {
  ARTS_TIME_REPORT

  const auto& data = atm_field[atm_key];
  if (not std::holds_alternative<GeodeticField3>(data.data))
    arts::user_error("The data for key {} is not a GeodeticField3", atm_key);
  const auto& field = std::get<GeodeticField3>(data.data);
  const auto& alt   = field.grid<0>();
  const auto& lat   = field.grid<1>();
  const auto& lon   = field.grid<2>();

  path::fill_geometric_crossings(ray_path, surf_field, alt, lat, lon);
}

void ray_pathAddGeometricAltitudeGridCrossings(ArrayOfPropagationPathPoint& ray_path,
                                               const AscendingGrid&         alt_grid,
                                               const SurfaceField&          surf_field) {
  ARTS_TIME_REPORT

  path::fill_geometric_altitude_crossings(ray_path, surf_field, alt_grid);

  // Only points inside alt_grid must be crossings of it.  ray_pathRemoveOutsideAltitudeGrid removes those outside it
  if (stdr::any_of(ray_path, [&alt_grid](const PropagationPathPoint& p) {
        const Numeric alt = p.altitude();
        return not alt_grid.empty() and alt >= alt_grid.front() and alt <= alt_grid.back() and
               not stdr::binary_search(alt_grid, alt);
      }))
    arts::user_error("Failed to add only geometric altitude grid crossings");
}

void ray_pathRemoveOutsideAltitudeGrid(ArrayOfPropagationPathPoint& ray_path, const AscendingGrid& alt_grid) {
  ARTS_TIME_REPORT

  const auto outside = [&alt_grid](const PropagationPathPoint& p) {
    return alt_grid.empty() or p.altitude() < alt_grid.front() or p.altitude() > alt_grid.back();
  };

  // The last point is the background of the path, so it is kept if there is no point inside alt_grid
  if (stdr::all_of(ray_path, outside)) {
    if (not ray_path.empty()) ray_path.erase(ray_path.begin(), ray_path.end() - 1);
  } else {
    std::erase_if(ray_path, outside);
  }
}

void ray_pathFillGeometricHalfStep(ArrayOfPropagationPathPoint& ray_path,
                                   const SurfaceField&          surf_field,
                                   const Numeric&               max_step) {
  ARTS_TIME_REPORT

  path::fill_geometric_by_half_steps(ray_path, surf_field, max_step);
}

void ray_pathFillGeometricStepwise(ArrayOfPropagationPathPoint& ray_path,
                                   const SurfaceField&          surf_field,
                                   const Numeric&               max_step) {
  ARTS_TIME_REPORT

  path::fill_geometric_stepwise(ray_path, surf_field, max_step);
}

void ray_pathFillGeometricByAbsorption(ArrayOfPropagationPathPoint& ray_path,
                                       const SurfaceField&          surf_field,
                                       const Geodetic3Operator&     absorption_estimate_operator,
                                       const Numeric&               max_tau,
                                       const Numeric&               cutoff_tau,
                                       const Numeric&               min_stepsize) try {
  ARTS_TIME_REPORT

  if (not(max_tau > 0.0)) arts::user_error("max_tau must be positive, it is {}", max_tau);
  if (not(min_stepsize > 0.0)) arts::user_error("min_stepsize must be positive, it is {}", min_stepsize);

  const Size np = ray_path.size();
  if (np < 2) return;

  const auto [alt, lat, lon] = path::coordinates(ray_path);
  const Vector absorption    = absorption_estimate_operator(alt, lat, lon);
  if (absorption.size() != np)
    arts::user_error(
        "*absorption_estimate_operator* gives {} values for the {} points of the path", absorption.size(), np);

  const Vector r = path::distance(ray_path, surf_field.ellipsoid);

  ArrayOfPropagationPathPoint filled;
  filled.reserve(np);
  ArrayOfPropagationPathPoint step;
  Numeric                     tau = 0.0;
  for (Size ip = 0; ip < np - 1; ip++) {
    filled.push_back(ray_path[ip]);

    // The optical thickness of the step by the larger absorption of its points, refined while the path is not opaque
    const Numeric dtau = std::max(absorption[ip], absorption[ip + 1]) * r[ip];
    if (tau < cutoff_tau and dtau > max_tau) {
      // At least 3 points are added, and otherwise the steps are not shorter than min_stepsize
      const Numeric new_r = std::min(std::nextafter(0.5 * r[ip], 0.0), std::max(min_stepsize, max_tau / dtau * r[ip]));
      step                = {ray_path[ip], ray_path[ip + 1]};
      path::fill_geometric_by_half_steps(step, surf_field, new_r);
      filled.insert_range(filled.end(), step | stdv::drop(1) | stdv::take(step.size() - 2));
    }

    tau += dtau;
  }
  filled.push_back(ray_path.back());

  ray_path = std::move(filled);
}
ARTS_METHOD_ERROR_CATCH

void ray_pathFixUpdownAzimuth(ArrayOfPropagationPathPoint& ray_path) {
  ARTS_TIME_REPORT

  path::fix_updown_azimuth_to_first(ray_path);
}

void ray_pathAddLimbPoint(ArrayOfPropagationPathPoint& ray_path, const SurfaceField& surf_field) {
  ARTS_TIME_REPORT

  path::fill_geometric_limb(ray_path, surf_field);
}

void ray_pathRemoveNonAtm(ArrayOfPropagationPathPoint& ray_path) {
  ARTS_TIME_REPORT

  path::keep_only_atm(ray_path);
}

void ray_path_observer_agendaSetGeometric(Agenda&        ray_path_observer_agenda,
                                          const String&  max_step_option,
                                          const Numeric& surf_search_accuracy,
                                          const Numeric& remove_nearby,
                                          const AtmKey&  atm_key,
                                          const Index&   surf_safe_search,
                                          const Index&   remove_nearby_first,
                                          const Index&   add_crossings,
                                          const Index&   remove_non_crossings,
                                          const Index&   fix_updown_azimuth,
                                          const Index&   add_limb,
                                          const Index&   remove_non_atm,
                                          const Numeric& max_tau,
                                          const Numeric& cutoff_tau,
                                          const Numeric& min_stepsize) {
  ARTS_TIME_REPORT

  AgendaCreator creator("ray_path_observer_agenda");

  creator.add("ray_pathInit", SetWsv{"pos", "obs_pos"}, SetWsv{"los", "obs_los"}, SetWsv("as_sensor", Index{1}));

  creator.add("ray_pathSetGeometricExtremes",
              SetWsv("surf_search_accuracy", surf_search_accuracy),
              SetWsv("surf_safe_search", surf_safe_search));

  if (add_crossings) { creator.add("ray_pathAddGeometricGridCrossings", SetWsv("atm_key", atm_key)); }

  switch (to<ray_path_observer_agendaSetGeometricMaxStep>(max_step_option)) {
    case ray_path_observer_agendaSetGeometricMaxStep::half: creator.add("ray_pathFillGeometricHalfStep"); break;
    case ray_path_observer_agendaSetGeometricMaxStep::step: creator.add("ray_pathFillGeometricStepwise"); break;
    case ray_path_observer_agendaSetGeometricMaxStep::None: break;
  }

  if (remove_non_crossings) { creator.add("ray_pathRemoveNonGeometricGridCrossings", SetWsv("atm_key", atm_key)); }

  if (max_tau > 0.0) {
    creator.add("ray_pathFillGeometricByAbsorption",
                SetWsv("max_tau", max_tau),
                SetWsv("cutoff_tau", cutoff_tau),
                SetWsv("min_stepsize", min_stepsize));
  }

  if (fix_updown_azimuth) creator.add("ray_pathFixUpdownAzimuth");

  if (add_limb) creator.add("ray_pathAddLimbPoint");

  if (remove_non_atm) creator.add("ray_pathRemoveNonAtm");

  if (remove_nearby > 0.0) {
    creator.add("ray_pathRemoveNearby", SetWsv("min_dist", remove_nearby), SetWsv("first", remove_nearby_first));
  }

  ray_path_observer_agenda = std::move(creator).finalize(false);
}

void measurement_ray_pathsGeometric(ArrayOfArrayOfArrayOfPropagationPathPoint& measurement_ray_paths,
                                    const ArrayOfSensor&                       measurement_sensors,
                                    const AtmField&                            atm_field,
                                    const SurfaceField&                        surf_field,
                                    const Numeric&                             max_stepsize,
                                    const Numeric&                             surf_search_accuracy,
                                    const Index&                               add_limb,
                                    const Index&                               remove_non_atm,
                                    const Index&                               fix_updown_azi,
                                    const Index&                               surf_safe_search) {
  ARTS_TIME_REPORT

  const path::terrain surface(surf_field);

  measurement_ray_paths.resize(measurement_sensors.size());
  Size N = 0;
  for (Size isensor = 0; isensor < measurement_sensors.size(); isensor++) {
    measurement_ray_paths[isensor].resize(measurement_sensors[isensor].geometry.size());
    N += measurement_sensors[isensor].geometry.size();
  }

  std::string error{};

#pragma omp parallel if (arts_omp_parallel(-1, N > 1))
  {
    for (Size isensor = 0; isensor < measurement_sensors.size(); isensor++) {
      const auto& sensor = measurement_sensors[isensor];

#pragma omp for schedule(dynamic) nowait
      for (Size ip = 0; ip < sensor.geometry.size(); ip++) {
        try {
          // As ray_pathGeometric, with the surface prepared once
          auto& ray_path = measurement_ray_paths[isensor][ip];
          ray_pathInit(ray_path, atm_field, surf_field, sensor.geometry[ip].pos, sensor.geometry[ip].los, 1);
          path::set_geometric_extremes(
              ray_path, atm_field, surf_field, surface, surf_search_accuracy, static_cast<bool>(surf_safe_search));
          ray_pathFillGeometricStepwise(ray_path, surf_field, max_stepsize);
          if (add_limb) ray_pathAddLimbPoint(ray_path, surf_field);
          if (fix_updown_azi) ray_pathFixUpdownAzimuth(ray_path);
          if (remove_non_atm) ray_pathRemoveNonAtm(ray_path);
        } catch (const std::exception& e) {
#pragma omp critical
          if (error.empty())
            error = arts::format(R"(Sensor "{}", geometry {}:
{})",
                                 sensor.name(),
                                 ip,
                                 e.what());
        }
      }
    }
  }

  if (not error.empty()) arts::user_error("Errors occurred:\n{:}", error);
}

void ray_pathGeometric(ArrayOfPropagationPathPoint& ray_path,
                       const AtmField&              atm_field,
                       const SurfaceField&          surf_field,
                       const Numeric&               max_step,
                       const Vector3&               pos,
                       const Vector2&               los,
                       const Numeric&               surf_search_accuracy,
                       const Index&                 as_sensor,
                       const Index&                 add_limb,
                       const Index&                 remove_non_atm,
                       const Index&                 fix_updown_azimuth,
                       const Index&                 surf_safe_search) {
  ARTS_TIME_REPORT

  ray_pathInit(ray_path, atm_field, surf_field, pos, los, as_sensor);
  ray_pathSetGeometricExtremes(ray_path, atm_field, surf_field, surf_search_accuracy, surf_safe_search);
  ray_pathFillGeometricStepwise(ray_path, surf_field, max_step);
  if (add_limb) ray_pathAddLimbPoint(ray_path, surf_field);
  if (fix_updown_azimuth) ray_pathFixUpdownAzimuth(ray_path);
  if (remove_non_atm) ray_pathRemoveNonAtm(ray_path);
}

void ray_pointBackground(PropagationPathPoint& ray_point, const ArrayOfPropagationPathPoint& ray_path) {
  ARTS_TIME_REPORT

  if (ray_path.size() == 0) arts::user_error("Empty propagation path.");
  ray_point = ray_path.back();
}

void ray_pointForeground(PropagationPathPoint& ray_point, const ArrayOfPropagationPathPoint& ray_path) {
  ARTS_TIME_REPORT

  if (ray_path.size() == 0) arts::user_error("Empty propagation path.");
  ray_point = ray_path.front();
}

void ray_pointLowestFromPath(PropagationPathPoint& ray_point, const ArrayOfPropagationPathPoint& ray_path) {
  ARTS_TIME_REPORT

  if (ray_path.size() == 0) arts::user_error("Empty propagation path.");

  ray_point = *stdr::min_element(ray_path, [](const PropagationPathPoint& a, const PropagationPathPoint& b) {
    return a.altitude() < b.altitude();
  });
}

void ray_pointHighestFromPath(PropagationPathPoint& ray_point, const ArrayOfPropagationPathPoint& ray_path) {
  ARTS_TIME_REPORT

  if (ray_path.size() == 0) arts::user_error("Empty propagation path.");

  ray_point = *stdr::max_element(ray_path, [](const PropagationPathPoint& a, const PropagationPathPoint& b) {
    return a.altitude() < b.altitude();
  });
}

void ray_pathGeometricUplooking(ArrayOfPropagationPathPoint& ray_path,
                                const AtmField&              atm_field,
                                const SurfaceField&          surf_field,
                                const Numeric&               latitude,
                                const Numeric&               longitude,
                                const Numeric&               max_step) {
  ARTS_TIME_REPORT

  ray_pathGeometric(ray_path,
                    atm_field,
                    surf_field,
                    max_step,
                    {surf_field.single_value(SurfaceKey::h, latitude, longitude), latitude, longitude},
                    {0, 0},
                    1.0,
                    true,
                    false,
                    true,
                    true,
                    false);
}

void ray_pathGeometricDownlooking(ArrayOfPropagationPathPoint& ray_path,
                                  const AtmField&              atm_field,
                                  const SurfaceField&          surf_field,
                                  const Numeric&               latitude,
                                  const Numeric&               longitude,
                                  const Numeric&               max_step) {
  ARTS_TIME_REPORT

  ray_pathGeometric(ray_path,
                    atm_field,
                    surf_field,
                    max_step,
                    {atm_field.top_of_atmosphere, latitude, longitude},
                    {180, 0},
                    1.0,
                    true,
                    false,
                    true,
                    true,
                    false);
}

void ray_pointPastGeometric(PropagationPathPoint&              ray_point,
                            const ArrayOfPropagationPathPoint& ray_path,
                            const AtmField&                    atm_field,
                            const SurfaceField&                surf_field,
                            const Numeric&                     max_stepsize,
                            const Numeric&                     safe_search_accuracy,
                            const Index&                       search_safe) {
  ARTS_TIME_REPORT

  if (ray_path.size() == 0) arts::user_error("Empty propagation path.");

  ray_point = past_geometric(ray_path.back(), atm_field, surf_field, max_stepsize, safe_search_accuracy, search_safe);
}

void ray_pointPastRefractive(PropagationPathPoint&              ray_point,
                             const ArrayOfPropagationPathPoint& ray_path,
                             const AtmField&                    atm_field,
                             const SurfaceField&                surf_field,
                             const Numeric&                     max_stepsize,
                             const Numeric&                     single_dispersion,
                             const Numeric&                     safe_search_accuracy,
                             const Index&                       search_safe) {
  ARTS_TIME_REPORT

  using Conversion::sind, Conversion::asind;

  if (ray_path.size() == 0) arts::user_error("Empty propagation path.");

  PropagationPathPoint future = ray_path.back();

  // Snell's law with the zenith angle as the angle of incidence, keeping the upward/downward direction
  const Numeric sinza = (future.nreal / (1.0 + single_dispersion)) * sind(future.zenith());
  if (sinza >= 1.0) {
    future.zenith() = 180.0 - future.zenith();  // Total internal reflection
  } else {
    future.zenith() = future.zenith() > 90.0 ? 180.0 - asind(sinza) : asind(sinza);
  }

  future.nreal = 1 + single_dispersion;

  ray_point = past_geometric(future, atm_field, surf_field, max_stepsize, safe_search_accuracy, search_safe);
}
