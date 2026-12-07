"""
Build an absorption lookup table and use it in place of line-by-line calculations.

The table is computed once along the atmospheric profile, with temperature and
water vapour perturbations, and is then interpolated in the radiative transfer.
Notice that the brightness temperatures from the table agree with the
line-by-line ones even after the atmosphere has been made 10 K warmer.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

pa.data.download()
ws = pa.Workspace()

# %% Water vapour lines, frequency grid, and atmosphere
ws.abs_speciesSet(species=["H2O-161"])
ws.ReadCatalogData()
ws.abs_bandsSelectFrequencyByLine(fmax=1e12)
ws.freq_grid = np.linspace(10e9, 300e9, 291)

ws.surf_fieldPlanet(option="Earth")
ws.surf_field["t"] = 295.0
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)

# %% Compute the lookup table along the profile
ws.abs_lookup_dataCalc(
    lat=0.0,
    lon=0.0,
    alt_grid=np.linspace(0, 100e3, 101),
    temperature_perturbation=np.linspace(-30, 30, 9),
    water_perturbation=np.logspace(-1, 1, 9),
    water_affected_species=["H2O"],
)

# %% Downlooking brightness temperature for a 10 K warmer atmosphere
ws.atm_field["t"].data.data = np.asarray(ws.atm_field["t"].data.data) + 10.0
ws.spectral_rad_transform_operatorSet(option="Tb")
ws.spectral_rad_space_agendaSet(option="UniformCosmicBackground")
ws.spectral_rad_surface_agendaSet(option="Blackbody")
ws.ray_pathGeometric(pos=[100e3, 0, 0], los=[180.0, 0.0], max_stepsize=1000.0)


def tb(use_abs_lookup_data):
    ws.spectral_propmat_agendaAuto(use_abs_lookup_data=use_abs_lookup_data)
    ws.spectral_radClearskyEmission()
    ws.spectral_radApplyUnitFromSpectralRadiance()
    return ws.spectral_rad[:, 0] * 1.0


lbl = tb(0)
lut = tb(1)

# %% Plot
fig, (ax1, ax2) = plt.subplots(2, 1, sharex=True)
ax1.plot(ws.freq_grid / 1e9, lbl, label="Line-by-line")
ax1.plot(ws.freq_grid / 1e9, lut, "--", label="Lookup table")
ax1.set_ylabel("Brightness temperature [K]")
ax1.legend()
ax2.plot(ws.freq_grid / 1e9, lut - lbl)
ax2.set_xlabel("Frequency [GHz]")
ax2.set_ylabel("LUT - LBL [K]")

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
