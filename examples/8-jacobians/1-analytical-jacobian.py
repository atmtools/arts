"""
Temperature and water vapour Jacobians of a downlooking microwave sensor.

Each row of measurement_jac is the weighting function of one channel: the
change of its brightness temperature per change of the field at each altitude.
Notice how temperature channels closer to the 60 GHz oxygen band peak higher up.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

ws = pa.Workspace()
pa.data.download()

# %% Absorption, atmosphere, surface and a geometric path
ws.abs_speciesSet(species=["O2-PWR98", "H2O-PWR98"])
ws.ReadCatalogData()
ws.spectral_propmat_agendaAuto()
ws.surf_fieldPlanet(option="Earth")
ws.surf_field[pa.arts.SurfaceKey("t")] = 300.0
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.ray_path_observer_agendaSetGeometric()
ws.spectral_rad_transform_operatorSet(option="Tb")

# %% A nadir-looking sensor with one channel per frequency
freqs = np.array([22.235, 50.3, 52.8, 53.75, 54.4, 54.9, 55.5, 56.0, 57.6]) * 1e9
ws.measurement_sensorsSimple(freq_grid=freqs, pos=[300e3, 0, 0], los=[180, 0])

# %% Jacobian targets: temperature and H2O VMR on the grids of their fields
ws.jac_targetsInit()
ws.jac_targetsAddTemperature()
ws.jac_targetsAddSpeciesVMR(species="H2O")
ws.jac_targetsFinalize()

# %% The measurement and its Jacobian
ws.measurement_vecFromSensor()

# %% Plot the weighting functions
z = ws.atm_field["t"].data.grids[0] / 1e3
fig, axs = plt.subplots(1, 2, figsize=(10, 5), sharey=True)
for ax, target, unit in zip(axs, ws.jac_targets.atm, ["K/K", "K/VMR"]):
    jac = ws.measurement_jac[:, target.x_start : target.x_start + target.x_size]
    for f, row in zip(freqs, jac):
        ax.plot(row, z, label=f"{f / 1e9:.2f} GHz")
    ax.set(xlabel=f"Jacobian [{unit}]", title=str(target.type))
axs[0].set_ylabel("Altitude [km]")
axs[0].legend()
fig.tight_layout()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
