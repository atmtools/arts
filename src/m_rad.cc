#include <arts_omp.h>
#include <atm.h>
#include <enums.h>
#include <geodetic.h>
#include <jac_polyfit.h>
#include <jacobian.h>
#include <path_point.h>
#include <physics_funcs.h>
#include <rtepack.h>
#include <sensor.h>
#include <spectral_radiance_unit.h>
#include <surf.h>
#include <workspace.h>

#include <algorithm>
#include <exception>
#include <functional>
#include <ranges>
#include <span>

void spectral_rad_jacEmpty(StokvecMatrix         &spectral_rad_jac,
                           const AscendingGrid   &freq_grid,
                           const JacobianTargets &jac_targets) try {
  ARTS_TIME_REPORT

  spectral_rad_jac.resize(freq_grid.size(), jac_targets.x_size());
  spectral_rad_jac = Stokvec{0.0, 0.0, 0.0, 0.0};
}
ARTS_METHOD_ERROR_CATCH

void spectral_rad_jacFromBackground(StokvecMatrix             &spectral_rad_jac,
                                    const StokvecMatrix       &spectral_rad_bkg_jac,
                                    const TransmittanceMatrix &spectral_tramat) try {
  ARTS_TIME_REPORT

  const auto [nf, np, nq] = spectral_tramat.shape();

  //! The radiance derivative shape is the background shape
  spectral_rad_jac.resize(spectral_rad_bkg_jac.shape());

  if (nq == 0 or np == 0) return;

  const auto &&background_transmittance = spectral_tramat.P[joker, np - 1];

  //! Set the background radiance derivative as that which is seen after "this" swath
  for (Index iv = 0; iv < spectral_rad_jac.nrows(); iv++) {
    const auto b = spectral_rad_bkg_jac[iv];
    auto       s = spectral_rad_jac[iv];
    for (Index ix = 0; ix < spectral_rad_jac.ncols(); ix++) s[ix] = background_transmittance[iv] * b[ix];
  }
}
ARTS_METHOD_ERROR_CATCH

namespace {
/** Adds A J to spectral_rad_jac, one frequency at a time
 *
 * @param[inout] spectral_rad_jac [nf, nx]
 * @param spectral_rad_jac_path [nf, np, nt]
 * @param A [nx, np * nt], the derivative of the value of target it at path point ip by element x of the state
 */
void add_path_propagation(StokvecMatrix        &spectral_rad_jac,
                          const StokvecTensor3 &spectral_rad_jac_path,
                          const Sparse         &A) {
  if (A.nnz() == 0) return;

  const auto [nf, np, nt] = spectral_rad_jac_path.shape();
  const auto path         = spectral_rad_jac_path.view_as(nf, np * nt);
  for (Index iv = 0; iv < nf; iv++) mult(spectral_rad_jac[iv], A, path[iv], 1.0, 1.0);
}
}  // namespace

void spectral_rad_jacAddPathPropagation(StokvecMatrix                     &spectral_rad_jac,
                                        const StokvecTensor3              &spectral_rad_jac_path,
                                        const JacobianTargets             &jac_targets,
                                        const AtmField                    &atm_field,
                                        const ArrayOfPropagationPathPoint &ray_path) try {
  ARTS_TIME_REPORT

  const Size np = spectral_rad_jac_path.nrows();
  const Size nt = jac_targets.target_count();

  if (nt == 0) return;

  //! The derivative part from the atmosphere, by the weights of all points of the path at once, as the elements
  //! [x, ip * nt + it] of the derivative of the value of target it at point ip by element x of the state
  const auto [alt, lat, lon] = path::coordinates(ray_path);
  std::vector<FlatWeights> path_weights;
  ArrayOfIndex             state, point_target;
  std::vector<Numeric>     weights;
  for (auto &atm_block : jac_targets.atm) {
    if (not atm_field.contains(atm_block.type))
      arts::user_error("No {} in atm_field but in jac_targets", atm_block.type);
    atm_field[atm_block.type].flat_weight(path_weights, alt, lat, lon);
    for (Size ip = 0; ip < np; ip++) {
      for (const auto &[index, weight] : path_weights[ip]) {
        if (weight == 0.0) continue;
        state.push_back(atm_block.x_start + index);
        point_target.push_back(ip * nt + atm_block.target_pos);
        weights.push_back(weight);
      }
    }
  }

  Sparse A(spectral_rad_jac.ncols(), np * nt);
  A.insert_elements(weights.size(), state, point_target, Vector{std::move(weights)});
  add_path_propagation(spectral_rad_jac, spectral_rad_jac_path, A);
}
ARTS_METHOD_ERROR_CATCH

void spectral_rad_jacAddPathPropagationFromDerivatives(StokvecMatrix        &spectral_rad_jac,
                                                       const StokvecTensor3 &spectral_rad_jac_path,
                                                       const Sparse         &atm_path_derivatives) try {
  ARTS_TIME_REPORT

  const auto [nf, np, nt] = spectral_rad_jac_path.shape();

  if (atm_path_derivatives.nrows() != spectral_rad_jac.ncols() or atm_path_derivatives.ncols() != np * nt)
    arts::user_error(
        R"(*atm_path_derivatives* is {} x {}, but the state has {} elements and the path {} points of {} targets.

Keep the derivatives of the path by *atm_pathFromPathWithDerivatives*, as
*spectral_radClearskyEmissionModelDerivatives* does.
)",
        atm_path_derivatives.nrows(),
        atm_path_derivatives.ncols(),
        spectral_rad_jac.ncols(),
        np,
        nt);

  add_path_propagation(spectral_rad_jac, spectral_rad_jac_path, atm_path_derivatives);
}
ARTS_METHOD_ERROR_CATCH

void spectral_radApplyUnit(StokvecVector                  &spectral_rad,
                           StokvecMatrix                  &spectral_rad_jac,
                           const AscendingGrid            &freq_grid,
                           const PropagationPathPoint     &ray_point,
                           const SpectralRadianceUnitType &spectral_rad_transform_operator) try {
  ARTS_TIME_REPORT

  apply_spectral_radiance_unit(spectral_rad, spectral_rad_jac, freq_grid, ray_point, spectral_rad_transform_operator);
}
ARTS_METHOD_ERROR_CATCH

void spectral_radApplyForwardUnit(StokvecVector                  &spectral_rad,
                                  const AscendingGrid            &freq_grid,
                                  const PropagationPathPoint     &ray_point,
                                  const SpectralRadianceUnitType &spectral_rad_transform_operator) try {
  ARTS_TIME_REPORT

  StokvecMatrix spectral_rad_jac(freq_grid.size(), 0);

  spectral_radApplyUnit(spectral_rad, spectral_rad_jac, freq_grid, ray_point, spectral_rad_transform_operator);
}
ARTS_METHOD_ERROR_CATCH

namespace {
/** Whether the local workspace of an agenda can be kept from one call to the next
 *
 * An agenda copies the variables that it both reads from the calling workspace
 * and modifies.  A kept local workspace would start the next call from the
 * values that the previous call left in them, so only an agenda without such
 * variables keeps it.
 */
bool keep_local_workspace(const Agenda &agenda) { return agenda.get_copy().empty(); }

/** The radiance and its Jacobian of geometry ip of sensor isensor, in the unit of the transform
 *
 * local is the workspace a thread keeps for the agenda of the radiance from one geometry to the next, or nullptr for
 * a new one each time, see keep_local_workspace.
 */
using Simulation = std::function<void(Workspace *local, StokvecVector &, StokvecMatrix &, Size isensor, Size ip)>;

/** The radiance and its Jacobian of geometry ip of a sensor, in the unit of the transform
 *
 * lws is the local workspace of spectral_rad_observer_agenda, or nullptr for a
 * new one.  A thread that keeps it from one geometry to the next lets the
 * variables that the agenda computes keep their memory, instead of allocating
 * them anew for every geometry, see keep_local_workspace.
 */
void simulate(const Workspace                &ws,
              Workspace                      *lws,
              StokvecVector                  &spectral_rad,
              StokvecMatrix                  &spectral_rad_jac,
              const Sensor                   &sensor,
              const Size                      ip,
              const JacobianTargets          &jac_targets,
              const AtmField                 &atm_field,
              const SurfaceField             &surf_field,
              const SubsurfaceField          &subsurf_field,
              const AtmSpectralField         &atm_spectral_field,
              const SurfaceSpectralField     &surf_spectral_field,
              const SubsurfaceSpectralField  &subsurf_spectral_field,
              const SpectralRadianceUnitType &spectral_rad_transform_operator,
              const Agenda                   &spectral_rad_observer_agenda) {
  ArrayOfPropagationPathPoint ray_path;

  Workspace used = spectral_rad_observer_agendaExecute(ws,
                                                       spectral_rad,
                                                       spectral_rad_jac,
                                                       ray_path,
                                                       sensor.freq_grid,
                                                       jac_targets,
                                                       sensor.geometry[ip].pos,
                                                       sensor.geometry[ip].los,
                                                       atm_field,
                                                       surf_field,
                                                       subsurf_field,
                                                       atm_spectral_field,
                                                       surf_spectral_field,
                                                       subsurf_spectral_field,
                                                       spectral_rad_observer_agenda,
                                                       lws);
  if (lws) *lws = std::move(used);

  if (ray_path.empty()) arts::user_error("No ray path found");
  apply_spectral_radiance_unit(
      spectral_rad, spectral_rad_jac, sensor.freq_grid, ray_path.front(), spectral_rad_transform_operator);
}

void low_memory(Vector              &measurement_vec,
                Matrix              &measurement_jac,
                const ArrayOfSensor &measurement_sensors,
                const Simulation    &simulation,
                bool                 keep_local) {
  ARTS_TIME_REPORT

  Size N = 0;
  for (const auto &sensor : measurement_sensors) N += sensor.geometry.size();

  std::string error{};

#pragma omp parallel if (arts_omp_parallel(-1, N > 1))
  {
    Workspace  lws{WorkspaceInitialization::Empty};
    Workspace *local = keep_local ? &lws : nullptr;
    Size       start = 0;

    //! The threads of a team add their geometries to the same elements, each value atomically
    const bool atomic = arts_omp_get_num_threads() > 1;

    for (Size isensor = 0; isensor < measurement_sensors.size(); isensor++) {
      const auto &sensor = measurement_sensors[isensor];

      //! Dynamic scheduling as some simulations may take much longer time than others
#pragma omp for schedule(dynamic) nowait
      for (Size ip = 0; ip < sensor.geometry.size(); ip++) {
        try {
          StokvecVector spectral_rad;
          StokvecMatrix spectral_rad_jac;

          simulation(local, spectral_rad, spectral_rad_jac, isensor, ip);

          for (Size ie = 0; ie < sensor.elements.size(); ++ie) {
            const auto weights = sensor::geometry_weights(sensor.elements[ie], ip);
            if (weights.empty()) continue;

            const Numeric y  = sensor::sumup(weights, spectral_rad);
            Numeric      &yi = measurement_vec[start + ie];
            if (atomic) {
#pragma omp atomic
              yi += y;
              sensor::atomic_sumup(measurement_jac[start + ie], weights, spectral_rad_jac);
            } else {
              yi += y;
              sensor::sumup(measurement_jac[start + ie], weights, spectral_rad_jac);
            }
          }
        } catch (const std::exception &e) {
#pragma omp critical
          if (error.empty())
            error = arts::format(R"(Sensor "{}", geometry {}:
{})",
                                 sensor.name(),
                                 ip,
                                 e.what());
        }
      }

      start += sensor.elements.size();
    }
  }

  if (not error.empty()) arts::user_error("Errors occurred:\n{:}", error);
}

void high_performance(Vector              &measurement_vec,
                      Matrix              &measurement_jac,
                      const ArrayOfSensor &measurement_sensors,
                      const Size           J,
                      const Simulation    &simulation,
                      bool                 keep_local) {
  ARTS_TIME_REPORT

  const Size M = measurement_vec.size();

  //! The radiance of every geometry of every sensor
  std::vector<std::vector<std::pair<StokvecVector, StokvecMatrix>>> cache(measurement_sensors.size());
  Size                                                              N = 0;
  for (Size isensor = 0; isensor < measurement_sensors.size(); isensor++) {
    cache[isensor].resize(measurement_sensors[isensor].geometry.size());
    N += measurement_sensors[isensor].geometry.size();
  }

  std::string error{};

#pragma omp parallel if (arts_omp_parallel(-1, N > 1))
  {
    Workspace  lws{WorkspaceInitialization::Empty};
    Workspace *local = keep_local ? &lws : nullptr;
    for (Size isensor = 0; isensor < measurement_sensors.size(); isensor++) {
      const auto &sensor = measurement_sensors[isensor];

      //! Dynamic scheduling as some simulations may take much longer time than others
#pragma omp for schedule(dynamic) nowait
      for (Size ip = 0; ip < sensor.geometry.size(); ip++) {
        try {
          auto &[spectral_rad, spectral_rad_jac] = cache[isensor][ip];

          simulation(local, spectral_rad, spectral_rad_jac, isensor, ip);
        } catch (const std::exception &e) {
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

#pragma omp parallel if (arts_omp_parallel(-1, M > 1))
  {
    Size start = 0;
    for (Size isensor = 0; isensor < measurement_sensors.size(); isensor++) {
      const auto &sensor = measurement_sensors[isensor];
      const auto &data   = cache[isensor];

#pragma omp for schedule(dynamic) nowait
      for (Size ie = 0; ie < sensor.elements.size(); ++ie) {
        const Size iv = start + ie;

        const auto values = sensor.elements[ie].values();
        for (const auto &r : sensor.elements[ie].runs()) {
          const auto &[spectral_rad, spectral_rad_jac] = data[r.ip];

          for (Size k = 0; k < r.n; k++) {
            const Size     ifreq = r.f0 + k;
            const Stokvec &w     = values[r.start + k];

            measurement_vec[iv] += dot(w, spectral_rad[ifreq]);

            auto jac   = measurement_jac[iv];
            auto srjac = spectral_rad_jac[ifreq];
            for (Size ij = 0; ij < J; ij++) { jac[ij] += dot(w, srjac[ij]); }
          }
        }
      }

      start += sensor.elements.size();
    }
  }
}

void indexed(Vector              &measurement_vec,
             Matrix              &measurement_jac,
             const ArrayOfSensor &measurement_sensors,
             const Size           J,
             const Simulation    &simulation,
             bool                 keep_local) {
  ARTS_TIME_REPORT

  //! The elements of each sensor that have weights at each of its geometries
  std::vector<sensor::GeometryIndex> indices;
  indices.reserve(measurement_sensors.size());
  Size N = 0;
  for (const auto &sensor : measurement_sensors) {
    indices.emplace_back(sensor);
    N += sensor.geometry.size();
  }

  std::string error{};

#pragma omp parallel if (arts_omp_parallel(-1, N > 1))
  {
    Workspace  lws{WorkspaceInitialization::Empty};
    Workspace *local = keep_local ? &lws : nullptr;
    Size       start = 0;
    for (Size isensor = 0; isensor < measurement_sensors.size(); isensor++) {
      const auto &sensor = measurement_sensors[isensor];
      const auto &index  = indices[isensor];

      //! Dynamic scheduling as some simulations may take much longer time than others
#pragma omp for schedule(dynamic) nowait
      for (Size ip = 0; ip < sensor.geometry.size(); ip++) {
        try {
          StokvecVector spectral_rad;
          StokvecMatrix spectral_rad_jac;

          simulation(local, spectral_rad, spectral_rad_jac, isensor, ip);

          //! An element with weights at this geometry only is written by this thread only
          Size nshared = 0;
          for (const auto &[ie, weights] : index[ip]) {
            if (index.geometry_count(ie) > 1) {
              nshared++;
              continue;
            }

            measurement_vec[start + ie] += sensor::sumup(weights, spectral_rad);
            sensor::sumup(measurement_jac[start + ie], weights, spectral_rad_jac);
          }

          if (nshared == 0) continue;

          //! The other elements are summed here, and only the adding to them is locked
          Vector shared_vec(nshared, 0.0);
          Matrix shared_jac(nshared, J, 0.0);
          Size   ishared = 0;
          for (const auto &[ie, weights] : index[ip]) {
            if (index.geometry_count(ie) == 1) continue;

            shared_vec[ishared] = sensor::sumup(weights, spectral_rad);
            sensor::sumup(shared_jac[ishared], weights, spectral_rad_jac);
            ishared++;
          }

#pragma omp critical
          {
            ishared = 0;
            for (const auto &entry : index[ip]) {
              if (index.geometry_count(entry.element) == 1) continue;

              measurement_vec[start + entry.element] += shared_vec[ishared];
              measurement_jac[start + entry.element] += shared_jac[ishared];
              ishared++;
            }
          }
        } catch (const std::exception &e) {
#pragma omp critical
          if (error.empty())
            error = arts::format(R"(Sensor "{}", geometry {}:
{})",
                                 sensor.name(),
                                 ip,
                                 e.what());
        }
      }

      start += sensor.elements.size();
    }
  }

  if (not error.empty()) arts::user_error("Errors occurred:\n{:}", error);
}

/** The measurement vector and its Jacobian of the sensors, the radiance of each geometry by simulation
 *
 * keep_local is whether a thread may keep the local workspace of the simulation's agenda from one geometry to the
 * next, see keep_local_workspace.
 */
void measurement(Vector                &measurement_vec,
                 Matrix                &measurement_jac,
                 const ArrayOfSensor   &measurement_sensors,
                 const JacobianTargets &jac_targets,
                 const String          &kernel,
                 const Simulation      &simulation,
                 bool                   keep_local) {
  const Size ny = measurement_size(measurement_sensors);

  measurement_vec.resize(ny);
  measurement_vec = 0.0;

  measurement_jac.resize(ny, jac_targets.x_size());
  measurement_jac = 0.0;

  if (ny == 0) return;

  for (auto &sensor : measurement_sensors) sensor.check();

  switch (to<MeasurementVectorSumupKernel>(kernel)) {
    using enum MeasurementVectorSumupKernel;
    case LowMem: low_memory(measurement_vec, measurement_jac, measurement_sensors, simulation, keep_local); break;
    case HighPerf:
      high_performance(
          measurement_vec, measurement_jac, measurement_sensors, jac_targets.x_size(), simulation, keep_local);
      break;
    case Indexed:
      indexed(measurement_vec, measurement_jac, measurement_sensors, jac_targets.x_size(), simulation, keep_local);
      break;
  }
}

/** Throws unless there is one path per geometry of each sensor, starting on the line of sight of its geometry
 *
 * A path starts at the position of its geometry, or where its line of sight enters the atmosphere, and its first
 * point looks back along the line of sight, towards the sensor.
 */
void check_ray_paths(const ArrayOfSensor                                &measurement_sensors,
                     std::span<const ArrayOfArrayOfPropagationPathPoint> ray_paths,
                     const Vector2                                      &ell) {
  if (ray_paths.size() != measurement_sensors.size())
    arts::user_error("measurement_ray_paths has paths for {} sensors, but measurement_sensors has {} sensors",
                     ray_paths.size(),
                     measurement_sensors.size());

  // The tolerance of the directions [rad], and of the distance of the start from the line of sight relative to its
  // distance along it, so that it holds through the geodetic conversions of the paths
  constexpr Numeric tolerance = 1e-6;

  for (Size isensor = 0; isensor < measurement_sensors.size(); isensor++) {
    const Sensor &sensor = measurement_sensors[isensor];
    if (ray_paths[isensor].size() != sensor.geometry.size())
      arts::user_error(R"(Sensor "{}" has {} geometries, but measurement_ray_paths has {} paths for it)",
                       sensor.name(),
                       sensor.geometry.size(),
                       ray_paths[isensor].size());

    for (Size ip = 0; ip < sensor.geometry.size(); ip++) {
      const auto &path = ray_paths[isensor][ip];
      if (path.empty()) arts::user_error(R"(Sensor "{}", geometry {}: its path is empty)", sensor.name(), ip);

      const auto [x, d]   = geodetic_los2ecef(sensor.geometry[ip].pos, sensor.geometry[ip].los, ell);
      const auto [x0, d0] = geodetic_los2ecef(path.front().pos, path.front().los, ell);
      const Vector3 along = x0 - x;
      const Numeric reach = dot(along, d);

      const bool looks_back = hypot(d0 + d) <= tolerance;
      const bool on_line    = reach >= -tolerance and hypot(along - reach * d) <= tolerance * (1.0 + reach);
      if (not looks_back or not on_line)
        arts::user_error(
            R"(Sensor "{}", geometry {} at {:B,} looking {:B,}: its path starts at {:B,} looking {:B,}, which is not on its line of sight looking back along it)",
            sensor.name(),
            ip,
            sensor.geometry[ip].pos,
            sensor.geometry[ip].los,
            path.front().pos,
            path.front().los);
    }
  }
}

//! As simulate, but along a given path by spectral_rad_path_agenda
void simulate_path(const Workspace                   &ws,
                   Workspace                         *lws,
                   StokvecVector                     &spectral_rad,
                   StokvecMatrix                     &spectral_rad_jac,
                   const Sensor                      &sensor,
                   const ArrayOfPropagationPathPoint &ray_path,
                   const JacobianTargets             &jac_targets,
                   const AtmField                    &atm_field,
                   const SurfaceField                &surf_field,
                   const SubsurfaceField             &subsurf_field,
                   const AtmSpectralField            &atm_spectral_field,
                   const SurfaceSpectralField        &surf_spectral_field,
                   const SubsurfaceSpectralField     &subsurf_spectral_field,
                   const SpectralRadianceUnitType    &spectral_rad_transform_operator,
                   const Agenda                      &spectral_rad_path_agenda) {
  Workspace used = spectral_rad_path_agendaExecute(ws,
                                                   spectral_rad,
                                                   spectral_rad_jac,
                                                   sensor.freq_grid,
                                                   jac_targets,
                                                   ray_path,
                                                   atm_field,
                                                   surf_field,
                                                   subsurf_field,
                                                   atm_spectral_field,
                                                   surf_spectral_field,
                                                   subsurf_spectral_field,
                                                   spectral_rad_path_agenda,
                                                   lws);
  if (lws) *lws = std::move(used);

  apply_spectral_radiance_unit(
      spectral_rad, spectral_rad_jac, sensor.freq_grid, ray_path.front(), spectral_rad_transform_operator);
}

//! The measurement of the sensors along their paths, see measurement_vecFromRayPaths
void measurement_from_paths(const Workspace                                    &ws,
                            Vector                                             &measurement_vec,
                            Matrix                                             &measurement_jac,
                            const ArrayOfSensor                                &measurement_sensors,
                            std::span<const ArrayOfArrayOfPropagationPathPoint> ray_paths,
                            const JacobianTargets                              &jac_targets,
                            const AtmField                                     &atm_field,
                            const SurfaceField                                 &surf_field,
                            const SubsurfaceField                              &subsurf_field,
                            const AtmSpectralField                             &atm_spectral_field,
                            const SurfaceSpectralField                         &surf_spectral_field,
                            const SubsurfaceSpectralField                      &subsurf_spectral_field,
                            const SpectralRadianceUnitType                     &spectral_rad_transform_operator,
                            const Agenda                                       &spectral_rad_path_agenda,
                            const String                                       &kernel) {
  check_ray_paths(measurement_sensors, ray_paths, surf_field.ellipsoid);

  measurement(
      measurement_vec,
      measurement_jac,
      measurement_sensors,
      jac_targets,
      kernel,
      [&](Workspace *local, StokvecVector &spectral_rad, StokvecMatrix &spectral_rad_jac, Size isensor, Size ip) {
        simulate_path(ws,
                      local,
                      spectral_rad,
                      spectral_rad_jac,
                      measurement_sensors[isensor],
                      ray_paths[isensor][ip],
                      jac_targets,
                      atm_field,
                      surf_field,
                      subsurf_field,
                      atm_spectral_field,
                      surf_spectral_field,
                      subsurf_spectral_field,
                      spectral_rad_transform_operator,
                      spectral_rad_path_agenda);
      },
      keep_local_workspace(spectral_rad_path_agenda));
}
}  // namespace

void measurement_vecFromSensor(const Workspace                &ws,
                               Vector                         &measurement_vec,
                               Matrix                         &measurement_jac,
                               const ArrayOfSensor            &measurement_sensors,
                               const JacobianTargets          &jac_targets,
                               const AtmField                 &atm_field,
                               const SurfaceField             &surf_field,
                               const SubsurfaceField          &subsurf_field,
                               const AtmSpectralField         &atm_spectral_field,
                               const SurfaceSpectralField     &surf_spectral_field,
                               const SubsurfaceSpectralField  &subsurf_spectral_field,
                               const SpectralRadianceUnitType &spectral_rad_transform_operator,
                               const Agenda                   &spectral_rad_observer_agenda,
                               const String                   &kernel) try {
  ARTS_TIME_REPORT

  measurement(
      measurement_vec,
      measurement_jac,
      measurement_sensors,
      jac_targets,
      kernel,
      [&](Workspace *local, StokvecVector &spectral_rad, StokvecMatrix &spectral_rad_jac, Size isensor, Size ip) {
        simulate(ws,
                 local,
                 spectral_rad,
                 spectral_rad_jac,
                 measurement_sensors[isensor],
                 ip,
                 jac_targets,
                 atm_field,
                 surf_field,
                 subsurf_field,
                 atm_spectral_field,
                 surf_spectral_field,
                 subsurf_spectral_field,
                 spectral_rad_transform_operator,
                 spectral_rad_observer_agenda);
      },
      keep_local_workspace(spectral_rad_observer_agenda));
}
ARTS_METHOD_ERROR_CATCH

void measurement_ray_pathsFromSensor(const Workspace                           &ws,
                                     ArrayOfArrayOfArrayOfPropagationPathPoint &measurement_ray_paths,
                                     const ArrayOfSensor                       &measurement_sensors,
                                     const Agenda                              &ray_path_observer_agenda) try {
  ARTS_TIME_REPORT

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
      const auto &sensor = measurement_sensors[isensor];

#pragma omp for schedule(dynamic) nowait
      for (Size ip = 0; ip < sensor.geometry.size(); ip++) {
        try {
          ray_path_observer_agendaExecute(ws,
                                          measurement_ray_paths[isensor][ip],
                                          sensor.geometry[ip].pos,
                                          sensor.geometry[ip].los,
                                          ray_path_observer_agenda);
        } catch (const std::exception &e) {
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
ARTS_METHOD_ERROR_CATCH

void measurement_vecFromRayPaths(const Workspace                                 &ws,
                                 Vector                                          &measurement_vec,
                                 Matrix                                          &measurement_jac,
                                 const ArrayOfSensor                             &measurement_sensors,
                                 const ArrayOfArrayOfArrayOfPropagationPathPoint &measurement_ray_paths,
                                 const JacobianTargets                           &jac_targets,
                                 const AtmField                                  &atm_field,
                                 const SurfaceField                              &surf_field,
                                 const SubsurfaceField                           &subsurf_field,
                                 const AtmSpectralField                          &atm_spectral_field,
                                 const SurfaceSpectralField                      &surf_spectral_field,
                                 const SubsurfaceSpectralField                   &subsurf_spectral_field,
                                 const SpectralRadianceUnitType                  &spectral_rad_transform_operator,
                                 const Agenda                                    &spectral_rad_path_agenda,
                                 const String                                    &kernel) try {
  ARTS_TIME_REPORT

  measurement_from_paths(ws,
                         measurement_vec,
                         measurement_jac,
                         measurement_sensors,
                         measurement_ray_paths,
                         jac_targets,
                         atm_field,
                         surf_field,
                         subsurf_field,
                         atm_spectral_field,
                         surf_spectral_field,
                         subsurf_spectral_field,
                         spectral_rad_transform_operator,
                         spectral_rad_path_agenda,
                         kernel);
}
ARTS_METHOD_ERROR_CATCH

namespace {
/** Overwrites the derivatives of the manual targets of a field by perturbing copies of the field
 *
 * The elements of the model state of all manual targets are perturbed in
 * parallel, each thread in its own copy of the field.  Each element is restored
 * after its simulation, so one copy serves all elements that a thread perturbs.
 * The data of a target and of the targets that overlap it share its model
 * state, so they are perturbed together.
 *
 * simulate returns the measurement vector for the perturbed field.
 */
template <typename Target, typename Field> void perturb_field(Matrix                    &measurement_jac,
                                                              const Vector              &measurement_vec,
                                                              const std::vector<Target> &targets,
                                                              const Field               &field,
                                                              const auto                &simulate) {
  //! The manual elements, as the index of the target and the element of its model state
  std::vector<std::pair<Size, Size>> elements;
  for (Size it = 0; it < targets.size(); it++) {
    const Target &target = targets[it];
    if (not target.manual or Jacobian::is_overlap(target)) continue;
    for (Size k = 0; k < target.x_size; k++) elements.emplace_back(it, k);
  }

  if (elements.empty()) return;

  std::string error{};

#pragma omp parallel if (arts_omp_parallel(elements.size()))
  {
    Field perturbed = field;

#pragma omp for schedule(dynamic)
    for (Size ie = 0; ie < elements.size(); ie++) {
      const Target &target = targets[elements[ie].first];
      const Size    k      = elements[ie].second;

      try {
        std::vector<VectorView> data(std::from_range, stdv::single(perturbed[target.type].flat_view()));
        if constexpr (requires { target.overlap_key; }) {
          for (const Target &other : targets) {
            if (other.overlap and other.overlap_key == target.type) data.push_back(perturbed[other.type].flat_view());
          }
        }

        Vector original(data.size());
        for (Size i = 0; i < data.size(); i++) {
          original[i]  = data[i][k];
          data[i][k]  += target.d;
        }

        const Vector y = simulate(perturbed);

        for (Size i = 0; i < data.size(); i++) data[i][k] = original[i];

        for (Size iy = 0; iy < y.size(); iy++) {
          measurement_jac[iy, target.x_start + k] = (y[iy] - measurement_vec[iy]) / target.d;
        }
      } catch (const std::exception &e) {
#pragma omp critical
        if (error.empty()) error = arts::format("Target {}, element {}:\n{}", target.type, k, e.what());
      }
    }
  }

  if (not error.empty()) arts::user_error("{}", error);
}
}  // namespace

namespace {
/** Overwrites the derivatives of the manual targets in measurement_jac, see measurement_jacPerturbationFromSensor
 *
 * measurement(sensors, first, atm, surf, subsurf, atm_spectral, surf_spectral, subsurf_spectral) is the measurement
 * vector of sensors, those of measurement_sensors from index first on, for the fields, without derivatives.
 */
template <typename Measurement> void perturbation_jacobian(Matrix                        &measurement_jac,
                                                           const Vector                  &measurement_vec,
                                                           const ArrayOfSensor           &measurement_sensors,
                                                           const JacobianTargets         &jac_targets,
                                                           const AtmField                &atm_field,
                                                           const SurfaceField            &surf_field,
                                                           const SubsurfaceField         &subsurf_field,
                                                           const AtmSpectralField        &atm_spectral_field,
                                                           const SurfaceSpectralField    &surf_spectral_field,
                                                           const SubsurfaceSpectralField &subsurf_spectral_field,
                                                           const Measurement             &measurement) {
  const Size ny = measurement_size(measurement_sensors);
  if (static_cast<Size>(measurement_vec.size()) != ny)
    arts::user_error("measurement_vec has {} elements but measurement_sensors has {}", measurement_vec.size(), ny);
  if (measurement_jac.shape() != std::array{static_cast<Index>(ny), static_cast<Index>(jac_targets.x_size())})
    arts::user_error(
        "measurement_jac must have shape [{}, {}], got {:B,}", ny, jac_targets.x_size(), measurement_jac.shape());

  perturb_field(measurement_jac, measurement_vec, jac_targets.atm, atm_field, [&](const AtmField &f) {
    return measurement(measurement_sensors,
                       0,
                       f,
                       surf_field,
                       subsurf_field,
                       atm_spectral_field,
                       surf_spectral_field,
                       subsurf_spectral_field);
  });
  perturb_field(measurement_jac, measurement_vec, jac_targets.surf, surf_field, [&](const SurfaceField &f) {
    return measurement(measurement_sensors,
                       0,
                       atm_field,
                       f,
                       subsurf_field,
                       atm_spectral_field,
                       surf_spectral_field,
                       subsurf_spectral_field);
  });
  perturb_field(measurement_jac, measurement_vec, jac_targets.subsurf, subsurf_field, [&](const SubsurfaceField &f) {
    return measurement(measurement_sensors,
                       0,
                       atm_field,
                       surf_field,
                       f,
                       atm_spectral_field,
                       surf_spectral_field,
                       subsurf_spectral_field);
  });
  perturb_field(
      measurement_jac, measurement_vec, jac_targets.atm_spectral, atm_spectral_field, [&](const AtmSpectralField &f) {
        return measurement(measurement_sensors,
                           0,
                           atm_field,
                           surf_field,
                           subsurf_field,
                           f,
                           surf_spectral_field,
                           subsurf_spectral_field);
      });
  perturb_field(measurement_jac,
                measurement_vec,
                jac_targets.surf_spectral,
                surf_spectral_field,
                [&](const SurfaceSpectralField &f) {
                  return measurement(measurement_sensors,
                                     0,
                                     atm_field,
                                     surf_field,
                                     subsurf_field,
                                     atm_spectral_field,
                                     f,
                                     subsurf_spectral_field);
                });
  perturb_field(
      measurement_jac,
      measurement_vec,
      jac_targets.subsurf_spectral,
      subsurf_spectral_field,
      [&](const SubsurfaceSpectralField &f) {
        return measurement(
            measurement_sensors, 0, atm_field, surf_field, subsurf_field, atm_spectral_field, surf_spectral_field, f);
      });

  //! The polynomial offset of each sensor target, and the sensor grid that it offsets
  struct SensorOffset {
    Size   isensor;
    Size   start;
    Matrix dgrid;
    Vector grid;
  };

  std::vector<SensorOffset>          offsets;
  std::vector<std::pair<Size, Size>> coefficients;
  for (Size it = 0; it < jac_targets.sensor.size(); it++) {
    const auto &target = jac_targets.sensor[it];
    if (target.type.sensor_elem < 0 or static_cast<Size>(target.type.sensor_elem) >= measurement_sensors.size())
      arts::user_error("Bad sensor {}, out-of-bounds", target);

    const Size    isensor = static_cast<Size>(target.type.sensor_elem);
    const Sensor &sensor  = measurement_sensors[isensor];

    //! The derivative of the sensor grid with regards to the coefficients of the polynomial offset
    const auto *poly = target.inverse_state.f.target<polyinv_sensor_offset_t>();
    if (poly == nullptr)
      arts::user_error(R"(Sensor "{}": target {} has no polynomial offset model)", sensor.name(), target.type);

    auto &offset = offsets.emplace_back(SensorOffset{.isensor = isensor,
                                                     .start   = measurement_start(measurement_sensors, isensor),
                                                     .dgrid   = poly->normalized()(),
                                                     .grid    = sensor.flat(target.type.type)});
    if (static_cast<Size>(offset.dgrid.nrows()) != offset.grid.size() or
        static_cast<Size>(offset.dgrid.ncols()) != target.x_size)
      arts::user_error(
          R"(Sensor "{}": target {} has a polynomial offset model of shape {:B,} for {} grid points and {} coefficients)",
          sensor.name(),
          target.type,
          offset.dgrid.shape(),
          offset.grid.size(),
          target.x_size);

    for (Size k = 0; k < target.x_size; k++) coefficients.emplace_back(it, k);
  }

  std::string error{};

  //! Each coefficient of each sensor target perturbs and simulates a copy of its sensor only
#pragma omp parallel for if (arts_omp_parallel(coefficients.size())) schedule(dynamic)
  for (Size ic = 0; ic < coefficients.size(); ic++) {
    const auto         &target = jac_targets.sensor[coefficients[ic].first];
    const SensorOffset &offset = offsets[coefficients[ic].first];
    const Size          k      = coefficients[ic].second;

    try {
      ArrayOfSensor perturbed{measurement_sensors[offset.isensor]};

      Vector x = offset.grid;
      for (Size i = 0; i < x.size(); i++) x[i] += target.d * offset.dgrid[i, k];
      perturbed.front().unflatten(x, target.type.type);

      const Vector y = measurement(perturbed,
                                   offset.isensor,
                                   atm_field,
                                   surf_field,
                                   subsurf_field,
                                   atm_spectral_field,
                                   surf_spectral_field,
                                   subsurf_spectral_field);

      for (Size ie = 0; ie < y.size(); ie++) {
        measurement_jac[offset.start + ie, target.x_start + k] =
            (y[ie] - measurement_vec[offset.start + ie]) / target.d;
      }
    } catch (const std::exception &e) {
#pragma omp critical
      if (error.empty()) error = arts::format("Target {}, coefficient {}:\n{}", target.type, k, e.what());
    }
  }

  if (not error.empty()) arts::user_error("{}", error);
}
}  // namespace

void measurement_jacPerturbationFromSensor(const Workspace                &ws,
                                           Matrix                         &measurement_jac,
                                           const Vector                   &measurement_vec,
                                           const ArrayOfSensor            &measurement_sensors,
                                           const JacobianTargets          &jac_targets,
                                           const AtmField                 &atm_field,
                                           const SurfaceField             &surf_field,
                                           const SubsurfaceField          &subsurf_field,
                                           const AtmSpectralField         &atm_spectral_field,
                                           const SurfaceSpectralField     &surf_spectral_field,
                                           const SubsurfaceSpectralField  &subsurf_spectral_field,
                                           const SpectralRadianceUnitType &spectral_rad_transform_operator,
                                           const Agenda                   &spectral_rad_observer_agenda,
                                           const String                   &kernel) try {
  ARTS_TIME_REPORT

  const JacobianTargets no_targets{};
  perturbation_jacobian(measurement_jac,
                        measurement_vec,
                        measurement_sensors,
                        jac_targets,
                        atm_field,
                        surf_field,
                        subsurf_field,
                        atm_spectral_field,
                        surf_spectral_field,
                        subsurf_spectral_field,
                        [&](const ArrayOfSensor &sensors,
                            Size,
                            const AtmField                &atm,
                            const SurfaceField            &surf,
                            const SubsurfaceField         &subsurf,
                            const AtmSpectralField        &atm_spectral,
                            const SurfaceSpectralField    &surf_spectral,
                            const SubsurfaceSpectralField &subsurf_spectral) {
                          Vector y;
                          Matrix jac;
                          measurement_vecFromSensor(ws,
                                                    y,
                                                    jac,
                                                    sensors,
                                                    no_targets,
                                                    atm,
                                                    surf,
                                                    subsurf,
                                                    atm_spectral,
                                                    surf_spectral,
                                                    subsurf_spectral,
                                                    spectral_rad_transform_operator,
                                                    spectral_rad_observer_agenda,
                                                    kernel);
                          return y;
                        });
}
ARTS_METHOD_ERROR_CATCH

void measurement_jacPerturbationFromRayPaths(const Workspace                                 &ws,
                                             Matrix                                          &measurement_jac,
                                             const Vector                                    &measurement_vec,
                                             const ArrayOfSensor                             &measurement_sensors,
                                             const ArrayOfArrayOfArrayOfPropagationPathPoint &measurement_ray_paths,
                                             const JacobianTargets                           &jac_targets,
                                             const AtmField                                  &atm_field,
                                             const SurfaceField                              &surf_field,
                                             const SubsurfaceField                           &subsurf_field,
                                             const AtmSpectralField                          &atm_spectral_field,
                                             const SurfaceSpectralField                      &surf_spectral_field,
                                             const SubsurfaceSpectralField                   &subsurf_spectral_field,
                                             const SpectralRadianceUnitType &spectral_rad_transform_operator,
                                             const Agenda                   &spectral_rad_path_agenda,
                                             const String                   &kernel) try {
  ARTS_TIME_REPORT

  if (measurement_ray_paths.size() != measurement_sensors.size())
    arts::user_error("measurement_ray_paths has paths for {} sensors, but measurement_sensors has {} sensors",
                     measurement_ray_paths.size(),
                     measurement_sensors.size());

  const JacobianTargets no_targets{};
  perturbation_jacobian(measurement_jac,
                        measurement_vec,
                        measurement_sensors,
                        jac_targets,
                        atm_field,
                        surf_field,
                        subsurf_field,
                        atm_spectral_field,
                        surf_spectral_field,
                        subsurf_spectral_field,
                        [&](const ArrayOfSensor           &sensors,
                            Size                           first,
                            const AtmField                &atm,
                            const SurfaceField            &surf,
                            const SubsurfaceField         &subsurf,
                            const AtmSpectralField        &atm_spectral,
                            const SurfaceSpectralField    &surf_spectral,
                            const SubsurfaceSpectralField &subsurf_spectral) {
                          Vector y;
                          Matrix jac;
                          measurement_from_paths(ws,
                                                 y,
                                                 jac,
                                                 sensors,
                                                 std::span{measurement_ray_paths}.subspan(first, sensors.size()),
                                                 no_targets,
                                                 atm,
                                                 surf,
                                                 subsurf,
                                                 atm_spectral,
                                                 surf_spectral,
                                                 subsurf_spectral,
                                                 spectral_rad_transform_operator,
                                                 spectral_rad_path_agenda,
                                                 kernel);
                          return y;
                        });
}
ARTS_METHOD_ERROR_CATCH
