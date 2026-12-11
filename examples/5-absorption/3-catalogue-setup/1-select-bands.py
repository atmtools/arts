"""
Select the absorption lines you need from ARTS catalogue data.

The catalogue holds every band of a species.  Fewer bands and lines, and a line
cutoff, make the calculations faster.  Notice that the absorption inside the
kept 50-70 GHz range barely changes.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

pa.data.download()
ws = pa.Workspace()

# %% Read all bands of the main oxygen isotopologue
ws.abs_speciesSet(species=["O2-66"])
ws.ReadCatalogData()
print("All data:     ", len(ws.abs_bands), "bands,", ws.abs_bands.count_lines(), "lines")

# %% Keep the bands that have at least one line below 200 GHz
ws.abs_bandsSelectFrequencyByBand(fmax=200e9)
print("ByBand:       ", len(ws.abs_bands), "bands,", ws.abs_bands.count_lines(), "lines")

# %% Keep only the ground vibrational state band, by its quantum identifier
ws.abs_bandsKeepID(id="O2-66 ElecStateLabel X X Lambda 0 0 S 1 1 v 0 0")
print("KeepID:       ", len(ws.abs_bands), "bands,", ws.abs_bands.count_lines(), "lines")
full = pa.arts.AbsorptionBands(ws.abs_bands)

# %% Keep only the lines between 50 and 70 GHz, cut off 750 GHz from each line
ws.abs_bandsSelectFrequencyByLine(fmin=50e9, fmax=70e9)
ws.abs_bandsSetCutoff(option="ByLine", value=750e9)
print("ByLine+cutoff:", len(ws.abs_bands), "bands,", ws.abs_bands.count_lines(), "lines")

# %% Compare the absorption at the surface
atm = pa.arts.AtmPoint()
atm.temperature = 290
atm.pressure = 1e5
atm["O2"] = 0.21
f = np.linspace(40e9, 130e9, 451)

plt.semilogy(f / 1e9, full.spectral_propmat(f, atm)[:, 0], label="Band v 0 0")
plt.semilogy(f / 1e9, ws.abs_bands.spectral_propmat(f, atm)[:, 0], "--", label="50-70 GHz lines, cutoff")
plt.xlabel("Frequency [GHz]")
plt.ylabel("Absorption [1/m]")
plt.legend()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
