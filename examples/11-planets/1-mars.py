"""
A nadir spectrum of the carbon monoxide line at 345.8 GHz on Mars.

The Mars atmosphere, surface temperature and isotopologue ratios come from
the ARTS xml data.  Notice that the line is seen in absorption: the surface is
warmer than the atmosphere above it.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

ws = pa.Workspace()
pa.data.download()

# %% CO line absorption around the J = 3-2 line
f0 = 345.79599e9
ws.freq_grid = f0 + np.linspace(-100e6, 100e6, 201)
ws.abs_speciesSet(species=["CO-26"])
ws.ReadCatalogData()
ws.abs_bandsSelectFrequencyByLine(fmin=f0 - 1e9, fmax=f0 + 1e9)
ws.spectral_propmat_agendaAuto()

# %% Mars: ellipsoid, daytime surface temperature, atmosphere and isotopologue ratios
scenario = "planets/Mars/Ls0.day.dust-medium/"
ws.surf_fieldMars()
ws.surf_field["t"] = pa.arts.GriddedField2.fromxml(scenario + "surface_temperature.xml").make_geodetic()
ws.atm_fieldRead(toa=100e3, basename=scenario + "Ls0.day.dust-medium.sol-avg/",
                 missing_is_zero=True, extrapolation="Nearest")
ws.atm_fieldAppendLineIsotopologueData(basename="planets/Mars/isotopologue_ratios/", replace_existing=True)

# %% Look straight down from orbit
ws.spectral_rad_transform_operatorSet(option="Tb")
ws.ray_pathGeometric(pos=[300e3, 0, 0], los=[180, 0], max_stepsize=1000.0)
ws.spectral_radClearskyEmission()
ws.spectral_radApplyUnitFromSpectralRadiance()

# %% Plot
plt.plot((ws.freq_grid - f0) / 1e6, ws.spectral_rad[:, 0])
plt.xlabel("Frequency offset from 345.796 GHz [MHz]")
plt.ylabel("Brightness temperature [K]")
plt.title("Mars, CO 3-2 at nadir")

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
