"""
The water vapour Jacobian in four retrieval coordinates.

A toggle after jac_targetsFinalize changes the coordinate of a target, and
measurement_jacTransformations converts measurement_jac from per-VMR to it.
Notice that the relative and logarithmic Jacobians coincide at the state they
are taken around: both are VMR times the VMR Jacobian there.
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
ws.water_equivalent_pressure_operatorMK05()  # Saturation pressure for relative humidity
freqs = np.array([22.235, 23.8, 31.4]) * 1e9
ws.measurement_sensorsSimple(freq_grid=freqs, pos=[300e3, 0, 0], los=[180, 0])

# %% The H2O target in each coordinate
toggles = {
    "VMR": None,
    "relative": ws.jac_targetsToggleRelativeAtmTarget,
    "logarithmic": ws.jac_targetsToggleLogarithmicAtmTarget,
    "relative humidity": ws.jac_targetsToggleRelativeHumidityAtmTarget,
}
z = ws.atm_field["H2O"].data.grids[0] / 1e3
low = z <= 20  # Plot the troposphere only
fig, axs = plt.subplots(1, 4, figsize=(14, 4.5), sharey=True)
for ax, (name, toggle) in zip(axs, toggles.items()):
    ws.jac_targetsInit()
    ws.jac_targetsAddSpeciesVMR(species="H2O")
    ws.jac_targetsFinalize()
    if toggle is not None:
        toggle(key="H2O")
    ws.model_state_vecFromData()
    ws.measurement_vecFromSensor()
    ws.measurement_jacTransformations()
    for f, row in zip(freqs, ws.measurement_jac):
        ax.plot(row[low], z[low], label=f"{f / 1e9:.2f} GHz")
    ax.set(xlabel="Jacobian [K]", title=f"Per {name}")
axs[0].set_ylabel("Altitude [km]")
axs[0].legend()
fig.tight_layout()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
