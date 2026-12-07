"""
What a microwave sounder can constrain, before running any retrieval.

pyarts3.retrieval.information_from_workspace combines the Jacobian with the a
priori and measurement covariances of the OEM setup.  Notice that the degrees
of freedom are far fewer than the retrieved values, and fewer than the
channels: most patterns of the state are not seen by the sensor.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa
from pyarts3.retrieval import information_from_workspace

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
freqs = np.array([22.235, 23.8, 31.4, 50.3, 52.8, 53.75, 54.4, 54.9, 55.5, 56.0, 57.6]) * 1e9
ws.measurement_sensorsSimple(freq_grid=freqs, pos=[300e3, 0, 0], los=[180, 0])

# %% Retrieval setup: temperature (5 K) and logarithmic H2O (factor e^0.5) a priori
nz = ws.atm_field["t"].data.data.size
ws.oemInit()
ws.oemAddTemperature(matrix=np.diag(np.full(nz, 5.0**2)))
ws.oemAddSpeciesVMR(species="H2O", matrix=np.diag(np.full(nz, 0.5**2)))
ws.jac_targetsFinalize()
ws.jac_targetsToggleLogarithmicAtmTarget(key="H2O")

# %% The Jacobian at the a priori state; its simulated measurement stands in for a real one
ws.model_state_vecFromData()
ws.measurement_vecFromSensor()
ws.measurement_jacTransformations()
ws.oem.measurement_jac = ws.measurement_jac
ws.oemSetApriori()
ws.oemSetMeasurement()
ws.oemMeasurementCovmatConstant(value=0.3**2)
ws.oemFinalizeDiagonal()

# %% The information report
report = information_from_workspace(ws)
print(report.describe(max_states=0))
report.plot()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
