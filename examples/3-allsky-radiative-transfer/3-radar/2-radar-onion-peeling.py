"""
Retrieve a drizzle profile from radar reflectivities by onion peeling.

A "true" profile of drop number density gives synthetic 35 GHz reflectivities.
Starting from no drops, onion peeling fits gate by gate from the radar
outwards, so the attenuation by the drops already retrieved above is accounted
for at each lower gate.  The surface level lies below the first gate and keeps
its first guess.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

pa.data.download()
ws = pa.Workspace()

# %% Atmosphere with gas absorption
ws.abs_speciesSet(species=["O2-PWR98", "H2O-PWR98", "N2-SelfContStandardType"])
ws.ReadCatalogData()
ws.spectral_propmat_agendaAuto()
ws.surf_fieldPlanet(option="Earth")
ws.atm_fieldRead(toa=10e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)

# %% Drops of 0.6 mm diameter as Mie spheres (mass = 1000 pi/6 D^3), number density [1/m3] as state
nd = pa.arts.ScatteringSpeciesProperty("drops", pa.arts.ParticulateProperty.NumberDensity)
habit = pa.arts.ParticleHabit.liquid_sphere(
    [270.0, 300.0], [35e9], [0.6e-3], pa.arts.IrregularZenithAngleGrid(np.linspace(0, 180, 181))
)
ws.atm_scat_species = [pa.arts.ScatteringHabit(habit, pa.arts.MonodispersePSD(nd), 1000 * np.pi / 6, 3)]

# %% A nadir-looking radar at 10 km with 500 m range gates centred on the state grid
ws.freq_grid = [35e9]
ws.max_stepsize = 100.0
ws.ray_path_observer_agendaSetGeometric(max_step_option="step", add_crossings=1, remove_non_atm=1)
ws.measurement_sensorsInit()
ws.radar_range_limits = np.empty((0, 2))
ws.measurement_sensorsAddSimpleRadar(pos=[10e3, 0, 0], los=[180, 0], range_bins=np.arange(250.0, 6e3, 500.0))
radar = dict(transmitted_stokes=[1, 1, 0, 0], range_mode="Altitude", unit="Ze")
z = np.arange(0.0, 10.001e3, 500.0)


def set_drops(profile):
    ws.atm_field[nd] = pa.arts.GriddedField3(data=profile[:, None, None], grids=[z, [0.0], [0.0]])


# %% Synthetic observation of the true profile
truth = np.where(z < 5e3, 2e3 * np.exp(-(((z - 2e3) / 1.5e3) ** 2)), 0.0)
set_drops(truth)
ws.measurement_vecFromRadarSingleScattering(**radar)

# %% Retrieve the number density, starting from no drops (gates share levels, so sweep repeatedly)
set_drops(np.zeros_like(z))
ws.jac_targetsInit()
ws.jac_targetsAddAtmosphere(target=nd)
ws.jac_targetsFinalize()
ws.model_state_vecFromRadarOnionPeeling(**radar, max_sweeps=30)

# %% Plot
plt.plot(truth, z / 1e3, label="Truth")
plt.plot(ws.model_state_vec, z / 1e3, "o--", label="Onion peeling")
plt.xlabel("Drop number density [m$^{-3}$]")
plt.ylabel("Altitude [km]")
plt.legend()
if "ARTS_HEADLESS" not in os.environ:
    plt.show()
