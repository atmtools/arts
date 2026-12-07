"""
Passive Monte Carlo radiative transfer through a cloud.

An isotropically scattering (Henyey-Greenstein, g = 0) cloud between 5 and
12 km lowers the nadir brightness temperature by scattering away the warm
upwelling radiation.  Notice that the result is stochastic: a few hundred photon
histories per frequency leave visible noise on the cloudy spectrum.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

pa.data.download()
ws = pa.Workspace()

# %% Clear-sky absorption, atmosphere and surface
ws.freq_grid = np.linspace(171e9, 195e9, 5)
ws.abs_speciesSet(species=["O2-PWR98", "H2O-PWR98", "N2-SelfContStandardType"])
ws.ReadCatalogData()
ws.spectral_propmat_agendaAuto()
ws.surf_fieldPlanet(option="Earth")
ws.surf_field[pa.arts.SurfaceKey("t")] = 295.0
ws.atm_fieldRead(toa=30e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.ray_path_observer_agendaSetGeometric(max_step_option="step", add_crossings=1, remove_non_atm=1)
ws.spectral_rad_space_agendaSet(option="UniformCosmicBackground")
ws.spectral_rad_surface_agendaSet(option="Blackbody")
ws.spectral_rad_transform_operatorSet(option="Tb")

# %% A Henyey-Greenstein cloud: extinction [1/m], single-scattering albedo and asymmetry
z = np.asarray(ws.atm_field["t"].data.grids[0])
ws.atm_spectral_field["ext"] = pa.arts.SpectralGeodeticField4(
    data=np.where((z > 5e3) & (z < 12e3), 1e-4, 0.0)[None, :, None, None],
    grid_names=["frequency", "altitude", "latitude", "longitude"],
    grids=[[183e9], *ws.atm_field["t"].data.grids],
)
ws.atm_spectral_field["ssa"] = 0.5
ws.atm_spectral_field["g"] = 0.0


# %% Monte Carlo brightness temperature seen from 30 km, nadir
def monte_carlo(species):
    ws.atm_scat_species = species
    ws.spectral_radMonteCarlo(obs_pos=[30e3, 0, 0], obs_los=[180, 0], mc_seed=1,
                              mc_min_iter=500, mc_max_iter=500, mc_max_scatorder=10)
    ws.spectral_radApplyUnitFromSpectralRadiance()
    return np.asarray(ws.spectral_rad)[:, 0].copy()


clear = monte_carlo([])
cloudy = monte_carlo([pa.arts.HenyeyGreensteinScatterer("ext", "ssa", "g")])

# %% Plot
f = np.asarray(ws.freq_grid) / 1e9
plt.plot(f, clear, "o-", label="Clear sky")
plt.plot(f, cloudy, "s-", label="Cloudy")
plt.xlabel("Frequency [GHz]")
plt.ylabel("Brightness temperature [K]")
plt.legend()
if "ARTS_HEADLESS" not in os.environ:
    plt.show()
