"""
A temperature Jacobian computed by perturbation instead of analytically.

jac_targetsSetManualAtmTarget marks a target as manual, and
measurement_jacPerturbationFromSensor then overwrites its columns by finite
differences of measurement_vecFromSensor.  The two Jacobians should overlap.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

ws = pa.Workspace()
pa.data.download()

# %% Absorption, atmosphere, surface, path and a nadir-looking sensor
ws.abs_speciesSet(species=["O2-PWR98", "H2O-PWR98"])
ws.ReadCatalogData()
ws.spectral_propmat_agendaAuto()
ws.surf_fieldPlanet(option="Earth")
ws.surf_field[pa.arts.SurfaceKey("t")] = 300.0
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.ray_path_observer_agendaSetGeometric()
ws.spectral_rad_transform_operatorSet(option="Tb")
freqs = np.array([52.8, 54.4, 55.5, 57.6]) * 1e9
ws.measurement_sensorsSimple(freq_grid=freqs, pos=[300e3, 0, 0], los=[180, 0])

# %% Analytical temperature Jacobian
ws.jac_targetsInit()
ws.jac_targetsAddTemperature()
ws.jac_targetsFinalize()
ws.measurement_vecFromSensor()
jac_analytical = np.array(ws.measurement_jac)

# %% The same target by perturbing each temperature value by 0.01 K
ws.jac_targetsSetManualAtmTarget(key="t", d=0.01)
ws.measurement_vecFromSensor()
ws.measurement_jacPerturbationFromSensor()
jac_perturbed = np.array(ws.measurement_jac)

# %% Plot both
z = ws.atm_field["t"].data.grids[0] / 1e3
fig, ax = plt.subplots(figsize=(5, 5))
for f, ja, jp in zip(freqs, jac_analytical, jac_perturbed):
    (line,) = ax.plot(ja, z, label=f"{f / 1e9:.1f} GHz")
    ax.plot(jp, z, "o", color=line.get_color(), markersize=3)
ax.set(xlabel="Temperature Jacobian [K/K]", ylabel="Altitude [km]", ylim=(0, 60),
       title="Analytical (lines) and perturbation (dots)")
ax.legend()
fig.tight_layout()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
