#include <array_algo.h>
#include <arts_omp.h>
#include <workspace.h>

#include <ranges>

#include "matpack_mdspan_helpers_check.h"
#include "matpack_mdspan_helpers_grid_t.h"
#include "rtepack.h"

void spectral_rad_srcvec_pathFromPropmat(SourceVector&                 spectral_rad_srcvec_path,
                                         const ArrayOfSpectralPropmat& spectral_propmat_path,
                                         const ArrayOfAscendingGrid&   freq_grid_path,
                                         const ArrayOfAtmPoint&        atm_path,
                                         const JacobianTargets&        jac_targets) try {
  ARTS_TIME_REPORT

  const Index it = jac_targets.target_position(AtmKey::t);

  const Vector ts{std::from_range, atm_path | stdv::transform(&AtmPoint::temperature)};

  spectral_rad_srcvec_path.init(spectral_propmat_path, freq_grid_path, ts, it);
}
ARTS_METHOD_ERROR_CATCH

void spectral_rad_srcvec_pathZero(SourceVector&                 spectral_rad_srcvec_path,
                                  const ArrayOfSpectralPropmat& spectral_propmat_path,
                                  const ArrayOfAscendingGrid&   freq_grid_path) try {
  ARTS_TIME_REPORT

  if (not arr::same_size(spectral_propmat_path, freq_grid_path)) arts::user_error("All input must have the same size.");

  const Index np = Index(spectral_propmat_path.size());

  if (np == 0) {
    spectral_rad_srcvec_path.J.resize(spectral_rad_srcvec_path.J.nrows(), 0);
    spectral_rad_srcvec_path.dJ.resize(spectral_rad_srcvec_path.dJ.npages(), 0, spectral_rad_srcvec_path.dJ.ncols());
    return;
  }

  const auto  shp = spectral_propmat_path.front().shape();
  const Index nf  = shp[0];
  const Index nq  = shp[1];

  spectral_rad_srcvec_path.J.resize(nf, np);
  spectral_rad_srcvec_path.dJ.resize(nf, np, nq);

  for (const auto& pm : spectral_propmat_path) {
    if (not pm.ok()) arts::user_error("The propagation matrix data of some path point is inconsistent.");
  }

  for (const auto& f : freq_grid_path) {
    if (Index(f.size()) != nf) arts::user_error("All forward frequency grids must have {} frequencies.", nf);
  }

#pragma omp parallel for collapse(2) if (!arts_omp_in_parallel())
  for (Index i = 0; i < np; i++) {
    for (Index j = 0; j < nf; j++) {
      spectral_rad_srcvec_path.J[j, i]  = Stokvec{0.0};
      spectral_rad_srcvec_path.dJ[j, i] = Stokvec{0.0};
    }
  }
}
ARTS_METHOD_ERROR_CATCH
