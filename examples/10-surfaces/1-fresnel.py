"""
Microwave brightness temperatures over a flat dielectric surface.

The surface reflects by the Fresnel equations and emits the rest (Kirchhoff).
Notice how vertical and horizontal polarization part with angle, and how the
vertical polarization reaches unit emissivity at the Brewster angle.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

ws = pa.Workspace()
pa.data.download()

# %% A window channel with an absorbing atmosphere
ws.freq_grid = [36.5e9]
ws.abs_speciesSet(species=["O2-PWR98", "H2O-PWR98", "N2-SelfContStandardType"])
ws.ReadCatalogData()
ws.spectral_propmat_agendaAuto()
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.ray_path_observer_agendaSetGeometric()
ws.spectral_rad_transform_operatorSet(option="Tb")

# %% A flat surface of refractive index 1.8, reflecting by the Fresnel equations
ws.surf_fieldPlanet(option="Earth")
ws.surf_field["t"] = 270.0
ws.surf_field["scalar refractive index"] = 1.8
ws.spectral_rad_surface_agendaSet(option="SurfaceReflectance")
ws.spectral_surf_refl_agendaSet(option="FlatRealFresnel")

# %% Look down from just above the atmosphere at a range of angles
angles = np.linspace(0, 70, 36)
tb = []
for a in angles:
    ws.spectral_rad_observer_agendaExecute(obs_pos=[100e3, 0, 0], obs_los=[180 - a, 0])
    ws.spectral_radApplyUnitFromSpectralRadiance()
    tb.append(np.array(ws.spectral_rad[0]))
tb = np.array(tb)

# %% Plot vertical (I + Q) and horizontal (I - Q) brightness temperature
plt.plot(angles, tb[:, 0] + tb[:, 1], label="Vertical")
plt.plot(angles, tb[:, 0] - tb[:, 1], label="Horizontal")
plt.axvline(np.rad2deg(np.arctan(1.8)), color="k", ls=":", label="Brewster angle")
plt.xlabel("Nadir angle [deg]")
plt.ylabel("Brightness temperature [K]")
plt.legend()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
