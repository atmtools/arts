"""
Ocean emissivity from the TESSEM2 neural networks.

TESSEM2 gives the vertical and horizontal ocean emissivity from frequency,
incidence angle, wind speed, skin temperature and salinity.  Notice that wind
roughens the sea and raises the horizontal emissivity, while the vertical one
changes little at this angle.
"""

import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

ws = pa.Workspace()

# %% Load the two networks (one per polarization), kept with the ARTS tests
nets = Path(__file__).resolve().parents[2] / "tests" / "core" / "surf"
ws.tessem_neth = pa.arts.TessemNN.from_ascii(str(nets / "tessem_sav_net_H.txt"))
ws.tessem_netv = pa.arts.TessemNN.from_ascii(str(nets / "tessem_sav_net_V.txt"))
ws.spectral_surf_refl_agendaSet(option="Tessem")

# %% A sea surface seen at 53 degrees incidence
ws.freq_grid = np.linspace(10e9, 200e9, 39)
ws.surf_fieldPlanet(option="Earth")
ws.surf_field["t"] = 290.0
ws.surf_field["salinity"] = 0.035
ws.ray_point.pos = [0.0, 0.0, 0.0]
ws.ray_point.los = [180.0 - 53.0, 0.0]

# %% Emissivity is one minus reflectance; R[0, 0] +/- R[0, 1] are the V/H reflectances
for wind, ls in [(0.0, "-"), (15.0, "--")]:
    ws.surf_field["wind speed"] = wind
    ws.spectral_surf_refl_agendaExecute()
    r = np.array([[m[0, 0], m[0, 1]] for m in ws.spectral_surf_refl])
    f = ws.freq_grid / 1e9
    plt.plot(f, 1 - (r[:, 0] + r[:, 1]), "C0" + ls, label=f"V, {wind:.0f} m/s")
    plt.plot(f, 1 - (r[:, 0] - r[:, 1]), "C1" + ls, label=f"H, {wind:.0f} m/s")

plt.xlabel("Frequency [GHz]")
plt.ylabel("Emissivity [-]")
plt.legend()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
