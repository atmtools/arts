"""
Line mixing in the 60 GHz oxygen band at surface pressure.

The full ECS (energy-corrected sudden) relaxation matrix is compared with no
line mixing and with first-order Rosenkranz coefficients fitted to the ECS
model.  Notice how line mixing narrows the band and lowers the absorption in
its wings.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

pa.data.download()
ws = pa.Workspace()

# %% Keep the lines of the O2-66 ground-state band between 5 and 120 GHz
band = "O2-66 ElecStateLabel X X Lambda 0 0 S 1 1 v 0 0"
ws.abs_speciesSet(species=["O2-66"])
ws.ReadCatalogData()
ws.abs_bandsKeepID(id=band)
ws.abs_bandsSelectFrequencyByLine(fmin=5e9, fmax=120e9)

# %% ECS data for O2-66, averaged to an air bath gas
ws.WignerInit()
ws.abs_ecs_dataInit()
ws.abs_ecs_dataAddMakarov2020()
ws.abs_ecs_dataAddMeanAir(vmrs=[0.21, 0.79], species=["O2", "N2"])

# %% Surface atmosphere
ws.atm_point = pa.arts.AtmPoint()
ws.atm_point.temperature = 295
ws.atm_point.pressure = 1e5
ws.atm_point["O2"] = 0.21
ws.atm_point["N2"] = 0.79
f = np.linspace(40e9, 80e9, 401)


def absorption(lineshape):
    ws.abs_bands[band].lineshape = lineshape
    return ws.abs_bands.spectral_propmat(f, ws.atm_point, abs_ecs_data=ws.abs_ecs_data)[:, 0]


# %% Full ECS, no line mixing, and first-order Rosenkranz fitted to ECS
ecs = absorption("VP_ECS_MAKAROV")
ws.abs_bands.clear_linemixing()
nomix = absorption("VP_LTE")
ws.abs_bands[band].lineshape = "VP_ECS_MAKAROV"
ws.abs_bandsLineMixingAdaptation(temperatures=np.linspace(200, 350, 16), band_key=band)
rosenkranz = absorption("VP_LTE")

# %% Plot
plt.semilogy(f / 1e9, nomix, label="No line mixing")
plt.semilogy(f / 1e9, ecs, label="ECS")
plt.semilogy(f / 1e9, rosenkranz, "--", label="1st order Rosenkranz from ECS")
plt.xlabel("Frequency [GHz]")
plt.ylabel("Absorption [1/m]")
plt.legend()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
