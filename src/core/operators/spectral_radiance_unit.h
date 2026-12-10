#pragma once

#include <enumsSpectralRadianceUnitType.h>
#include <path_point.h>
#include <rtepack.h>

//! Converts spectral_rad and spectral_rad_jac, at the frequencies freq_grid and the ray_point, to the unit
void apply_spectral_radiance_unit(StokvecVector&              spectral_rad,
                                  StokvecMatrix&              spectral_rad_jac,
                                  const AscendingGrid&        freq_grid,
                                  const PropagationPathPoint& ray_point,
                                  SpectralRadianceUnitType    unit);
