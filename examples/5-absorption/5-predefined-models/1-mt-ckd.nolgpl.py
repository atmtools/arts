"""
The MT_CKD water vapour continuum next to water vapour line absorption.

MT_CKD is a predefined model with a self and a foreign continuum.  The
continuum is defined for lines cut off 25 cm-1 from their centre.  In the
800-1200 cm-1 window the continuum dominates between the lines.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

pa.data.download()
ws = pa.Workspace()

# %% Water vapour lines and the MT_CKD 4.3 continuum
ws.abs_speciesSet(species=["H2O-161", "H2O-SelfContCKDMT430", "H2O-ForeignContCKDMT430"])
ws.ReadCatalogData()
ws.abs_bandsSelectFrequencyByLine(fmax=pa.arts.convert.kaycm2freq(2600))
ws.abs_bandsSetCutoff(option="ByLine", value=pa.arts.convert.kaycm2freq(25))

# %% A humid surface atmosphere
ws.atm_point = pa.arts.AtmPoint()
ws.atm_point.temperature = 295
ws.atm_point.pressure = 1e5
ws.atm_point["H2O"] = 0.02
ws.atm_point["N2"] = 0.78
ws.atm_point["O2"] = 0.2
ws.jac_targetsInit()
ws.ray_point = pa.arts.PropagationPathPoint()
kayser = np.linspace(10, 2500, 1000)
ws.freq_grid = pa.arts.convert.kaycm2freq(kayser)

# %% Line and continuum absorption
ws.spectral_propmatInit()
ws.spectral_propmatAddLines()
lines = ws.spectral_propmat.K[:, 0] * 1.0
ws.spectral_propmatInit()
ws.spectral_propmatAddPredefined()
continuum = ws.spectral_propmat.K[:, 0] * 1.0

# %% Plot
plt.semilogy(kayser, lines, label="H2O lines, 25 cm$^{-1}$ cutoff")
plt.semilogy(kayser, continuum, label="MT_CKD 4.3 continuum")
plt.xlabel("Wavenumber [cm$^{-1}$]")
plt.ylabel("Absorption [1/m]")
plt.legend()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
