#include <array_algo.h>
#include <arts_omp.h>
#include <workspace.h>

void spectral_propmat_pathFromPath(const Workspace                   &ws,
                                   ArrayOfSpectralPropmat            &spectral_propmat_path,
                                   const Agenda                      &spectral_propmat_agenda,
                                   const ArrayOfAscendingGrid        &freq_grid_path,
                                   const ArrayOfVector3              &freq_wind_shift_jac_path,
                                   const JacobianTargets             &jac_targets,
                                   const ArrayOfPropagationPathPoint &ray_path,
                                   const ArrayOfAtmPoint             &atm_path) try {
  ARTS_TIME_REPORT

  const Size np = ray_path.size();
  spectral_propmat_path.resize(np);

  String error{};

#pragma omp parallel for if (!arts_omp_in_parallel())
  for (Size ip = 0; ip < np; ip++) {
    try {
      spectral_propmat_agendaExecute(ws,
                                     spectral_propmat_path[ip],
                                     freq_grid_path[ip],
                                     freq_wind_shift_jac_path[ip],
                                     jac_targets,
                                     {},
                                     ray_path[ip],
                                     atm_path[ip],
                                     spectral_propmat_agenda);
    } catch (const std::runtime_error &e) {
#pragma omp critical
      if (error.empty()) error = e.what();
    }
  }

  if (not error.empty()) throw std::runtime_error(error);
}
ARTS_METHOD_ERROR_CATCH

void spectral_propmat_path_species_splitFromPath(const Workspace                   &ws,
                                                 ArrayOfArrayOfSpectralPropmat     &spectral_propmat_path_species_split,
                                                 const Agenda                      &spectral_propmat_agenda,
                                                 const ArrayOfAscendingGrid        &freq_grid_path,
                                                 const ArrayOfVector3              &freq_wind_shift_jac_path,
                                                 const JacobianTargets             &jac_targets,
                                                 const ArrayOfPropagationPathPoint &ray_path,
                                                 const ArrayOfAtmPoint             &atm_path,
                                                 const ArrayOfSpeciesEnum          &select_species_list) try {
  ARTS_TIME_REPORT

  const Size ns = select_species_list.size();
  const Size np = ray_path.size();

  spectral_propmat_path_species_split.resize(ns);
  for (auto &s : spectral_propmat_path_species_split) s.resize(np);

  String error{};

#pragma omp parallel for if (!arts_omp_in_parallel()) collapse(2)
  for (Size is = 0; is < ns; is++) {
    for (Size ip = 0; ip < np; ip++) {
      try {
        spectral_propmat_agendaExecute(ws,
                                       spectral_propmat_path_species_split[is][ip],
                                       freq_grid_path[ip],
                                       freq_wind_shift_jac_path[ip],
                                       jac_targets,
                                       select_species_list[is],
                                       ray_path[ip],
                                       atm_path[ip],
                                       spectral_propmat_agenda);
      } catch (const std::runtime_error &e) {
#pragma omp critical
        if (error.empty()) error = e.what();
      }
    }
  }

  if (not error.empty()) throw std::runtime_error(error);
}
ARTS_METHOD_ERROR_CATCH
