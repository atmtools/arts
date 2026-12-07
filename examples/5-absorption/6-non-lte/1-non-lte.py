"""
Non-LTE radiance of the 557 GHz water vapour line.

Non-LTE line absorption uses the populations of the upper and lower energy
levels stored in the atmospheric field.  They are initialised from LTE here,
and then the upper level is underpopulated by 2 % above 50 km, as an external
non-LTE model could provide.  Notice the tens of kelvin this changes: at this low
frequency the population ratio is close to one, so the line source is very sensitive to it.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

pa.data.download()
ws = pa.Workspace()

# %% Keep only the 557 GHz line, in a band of its own whose key holds the line's levels
ws.abs_speciesSet(species=["H2O-161"])
ws.ReadCatalogData()
key = "H2O-161 ElecStateLabel X X v1 0 0 v2 0 0 v3 0 0"
ws.abs_bandsKeepID(id=key, line=23)
band = ws.abs_bands[key]
ws.abs_bands = {f"{key} {band.lines[0].qn}": band}

# %% Atmosphere, surface, and a downlooking geometry
ws.surf_fieldPlanet(option="Earth")
ws.surf_field["t"] = 295.0
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.freq_grid = np.linspace(-30e6, 30e6, 301) + band.lines[0].f0
ws.spectral_rad_transform_operatorSet(option="Tb")
ws.spectral_rad_space_agendaSet(option="UniformCosmicBackground")
ws.spectral_rad_surface_agendaSet(option="Blackbody")
ws.spectral_propmat_agendaAuto()
ws.ray_pathGeometric(pos=[100e3, 0, 0], los=[180.0, 0.0], max_stepsize=1000.0)


def tb():
    ws.spectral_radClearskyEmission()
    ws.spectral_radApplyUnitFromSpectralRadiance()
    return ws.spectral_rad[:, 0] * 1.0


# %% LTE
lte = tb()

# %% Non-LTE: initialise the level populations from LTE, then perturb the upper level
ws.abs_bandsSetNonLTE()
ws.atm_fieldInitializeNonLTE()
upper = ws.atm_field.nlte[pa.arts.QuantumLevelIdentifier("H2O-161 ElecStateLabel X J 1 Ka 1 Kc 0 v1 0 v2 0 v3 0")].data
populations = np.asarray(upper.data)
populations[np.asarray(upper.grids[0]) > 50e3] *= 0.98
upper.data = populations
nlte = tb()

# %% Plot
df = (ws.freq_grid - band.lines[0].f0) / 1e6
plt.plot(df, lte, label="LTE")
plt.plot(df, nlte, "--", label="Upper level x0.98 above 50 km")
plt.xlabel("Frequency offset [MHz]")
plt.ylabel("Brightness temperature [K]")
plt.legend()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
