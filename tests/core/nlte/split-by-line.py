"""
Non-LTE needs bands of one line whose keys name the line's upper and lower levels.

Catalogue bands group many lines under a key without their rotational quantum
numbers, so non-LTE rejects them, even with one line left.  Split by line, every
line is a band of its own, and the levels initialised from LTE at temperature T
have the Boltzmann ratio n_u / n_l = (g_u / g_l) exp(-h f0 / (k T)).  The
tolerance is a few ulp times the largest exponent, which amplifies rounding.
"""

import numpy as np
import pyarts3 as pa

H = 6.62607015e-34
K = 1.380649e-23
T = 250.0
EPS = np.finfo(float).eps
KEY = "H2O-161 ElecStateLabel X X v1 0 0 v2 0 0 v3 0 0"


def workspace():
    ws = pa.Workspace()
    ws.abs_speciesSet(species=["H2O-161"])
    ws.ReadCatalogData()
    ws.atm_fieldInit(toa=100e3)
    ws.atm_field["t"] = T
    return ws


def rejected(method):
    try:
        method()
    except RuntimeError:
        return True
    return False


# Many lines in catalogue bands
ws = workspace()
ws.abs_bandsSelectFrequencyByLine(fmin=300e9, fmax=1000e9)
before = sorted(line.f0 for band in ws.abs_bands.values() for line in band.lines)
assert any(len(band.lines) > 1 for band in ws.abs_bands.values())
assert rejected(ws.abs_bandsSetNonLTE)
assert rejected(ws.atm_fieldInitializeNonLTE)

ws.abs_bandsSplitByLine()
assert len(ws.abs_bands) == len(before)
assert all(len(band.lines) == 1 for band in ws.abs_bands.values())
assert sorted(band.lines[0].f0 for band in ws.abs_bands.values()) == before
ws.abs_bandsSetNonLTE()
ws.atm_fieldInitializeNonLTE()

# One line, but under the catalogue key
ws = workspace()
ws.abs_bandsKeepID(id=KEY, line=23)
assert rejected(ws.abs_bandsSetNonLTE)
assert rejected(ws.atm_fieldInitializeNonLTE)

ws.abs_bandsSplitByLine()
ws.atm_fieldInitializeNonLTE()
line = list(ws.abs_bands.values())[0].lines[0]
upper = ws.atm_field.nlte[pa.arts.QuantumLevelIdentifier("H2O-161 ElecStateLabel X J 1 Ka 1 Kc 0 v1 0 v2 0 v3 0")]
lower = ws.atm_field.nlte[pa.arts.QuantumLevelIdentifier("H2O-161 ElecStateLabel X J 1 Ka 0 Kc 1 v1 0 v2 0 v3 0")]

exponent = (line.e0 + H * line.f0) / (K * T)
expected = line.gu / line.gl * np.exp(-H * line.f0 / (K * T))
np.testing.assert_allclose(float(upper.data) / float(lower.data), expected, rtol=8 * EPS * (1 + exponent))
