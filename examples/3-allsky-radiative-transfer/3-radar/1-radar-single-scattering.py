"""
A downlooking 94 GHz cloud radar above rain.

The rain drops are Mie spheres with a Wang (2016) size distribution on a rain
water content profile.  The radar gives one reflectivity per range gate.
Notice how attenuation by the rain itself darkens the lower gates compared
with backscatter alone.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

pa.data.download()
ws = pa.Workspace()

# %% Atmosphere with gas absorption, and a rain profile below 4 km
ws.abs_speciesSet(species=["O2-PWR98", "H2O-PWR98", "N2-SelfContStandardType"])
ws.ReadCatalogData()
ws.spectral_propmat_agendaAuto()
ws.surf_fieldPlanet(option="Earth")
ws.atm_fieldRead(toa=20e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
rwc = pa.arts.ScatteringSpeciesProperty("rain", pa.arts.ParticulateProperty.MassDensity)
z = np.linspace(0, 20e3, 81)
ws.atm_field[rwc] = pa.arts.GriddedField3(
    data=np.where(z < 4e3, 5e-4, 0.0)[:, None, None], grids=[z, [0.0], [0.0]]
)

# %% Rain as Mie spheres with a single-moment size distribution
habit = pa.arts.ParticleHabit.liquid_sphere(
    [270.0, 300.0], [94e9], np.logspace(-5, -2.5, 30), pa.arts.IrregularZenithAngleGrid(np.linspace(0, 180, 181))
)
ws.atm_scat_species = [
    pa.arts.ScatteringHabit(habit, pa.arts.MGDSingleMoment(rwc, "Wang16", 260, 310, False))
]

# %% A nadir-looking radar at 20 km with 250 m range gates
ws.freq_grid = [94e9]
ws.max_stepsize = 100.0
ws.ray_path_observer_agendaSetGeometric(max_step_option="step", add_crossings=1, remove_non_atm=1)
ws.measurement_sensorsInit()
ws.radar_range_limits = np.empty((0, 2))
bins = np.arange(0.0, 8.001e3, 250.0)
ws.measurement_sensorsAddSimpleRadar(pos=[20e3, 0, 0], los=[180, 0], range_bins=bins)

# %% Reflectivity with and without particle extinction, referenced to liquid water
dbze = {}
for scaling in [0.0, 1.0]:
    ws.measurement_vecFromRadarSingleScattering(
        transmitted_stokes=[1, 1, 0, 0], range_mode="Altitude", unit="dBZe", k2=-1, dbze_min=-30, pext_scaling=scaling
    )
    dbze[scaling] = np.asarray(ws.measurement_vec).copy()

# %% Plot
centres = 0.5 * (bins[1:] + bins[:-1]) / 1e3
plt.plot(dbze[0.0], centres, label="No particle extinction")
plt.plot(dbze[1.0], centres, label="With particle extinction")
plt.xlabel("Reflectivity [dBZe]")
plt.ylabel("Altitude [km]")
plt.legend()
if "ARTS_HEADLESS" not in os.environ:
    plt.show()
