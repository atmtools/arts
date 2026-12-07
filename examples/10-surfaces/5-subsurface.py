"""
Thermal emission from below the surface, computed with DISORT.

The subsurface is 2 m of absorbing (and possibly scattering) material that
is colder at the top than at depth.  Notice that the less it absorbs the deeper
the emission comes from and the warmer the brightness temperature, and that
scattering inside the material lowers it.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

ws = pa.Workspace()

# %% A nadir view at 10 GHz; without an atmosphere the sky is the cosmic background
ws.freq_grid = [10e9]
ws.surf_fieldPlanet(option="Earth")
ws.atm_fieldInit(toa=0.0)
ws.abs_speciesSet(species=[])
ws.spectral_propmat_agendaAuto()
ws.ray_path_observer_agendaSetGeometric()
ws.ray_point.pos = [0, 0, 0]
ws.ray_point.los = [0, 0]  # The upwelling radiation leaving the surface
ws.spectral_rad_transform_operatorSet(option="Tb")

# %% The subsurface temperature goes from 200 K at the top to 250 K at 2 m depth
depth = np.r_[0, -np.geomspace(1e-4, 2, 40)]  # Thin layers at the top, where the emission escapes
ws.subsurf_field.bottom_depth = depth[-1]
ws.subsurf_field["t"] = pa.arts.GeodeticField3(
    grids=[depth[::-1], [0], [0]],
    grid_names=["altitude", "latitude", "longitude"],
    data=(200 - 25 * depth[::-1]).reshape(-1, 1, 1),
)
ws.disort_settings_agendaSubsurfaceSetup()

# %% Brightness temperature against the absorption coefficient, without and with scattering
absorption = np.logspace(-1, 2, 16)
for ssa in [0.0, 0.5]:
    ws.subsurf_field["scalar ssa"] = ssa
    tb = []
    for a in absorption:
        ws.subsurf_field["scalar absorption"] = a
        ws.spectral_radSubsurfaceDisortEmission(depth_profile=depth, quadrature_dimension=16,
                                                fourier_mode_dimension=1, legendre_polynomial_dimension=1)
        ws.spectral_radApplyForwardUnit()
        tb.append(ws.spectral_rad[0, 0])
    plt.semilogx(absorption, tb, "o-", label=f"Single scattering albedo {ssa}")

plt.xlabel("Absorption coefficient [m$^{-1}$]")
plt.ylabel("Brightness temperature [K]")
plt.legend()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
