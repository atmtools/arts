"""
A limb sounder: a spectrometer around the 118.75 GHz oxygen line scanning the
limb over tangent altitudes from 10 to 60 km.

Each tangent altitude is one placement of the same instrument.  Notice that the
line centre is opaque at all tangent altitudes, while its wings turn
transparent as the tangent altitude rises.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

sensors = pa.arts.sensors
LINE = 118.750343e9
POS = [600e3, 0.0, 0.0]
TANGENT_ALTITUDES = np.arange(10e3, 61e3, 10e3)

ws = pa.Workspace()
pa.data.download()

# %% Cheap absorption and a tropical atmosphere; geometric paths through the limb
ws.abs_speciesSet(species=["O2-PWR98", "H2O-PWR98"])
ws.ReadCatalogData()
ws.spectral_propmat_agendaAuto()
ws.surf_fieldPlanet(option="Earth")
ws.surf_field["t"] = 300.0
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.max_stepsize = 10e3
ws.ray_path_observer_agendaSetGeometric(add_limb=1)
ws.spectral_rad_transform_operatorSet(option="Tb")

# %% A spectrometer of channels across +-1 GHz of the line, denser towards its centre
offsets = np.geomspace(0.1e6, 1e9, 20)
freqs = pa.arts.AscendingGrid(LINE + np.concatenate([-offsets[::-1], [0.0], offsets]))
builder = pa.arts.SensorBuilder(sensors.Spectrometer(freqs), sensors.PencilBeamAntenna())

# %% The line of sight of each tangent altitude; the observer looks along the mirror of the tangent zenith
ell = ws.surf_field.ellipsoid
los = [[180.0 - pa.arts.geodetic.geometric_tangent_zenith(POS, ell, z), 0.0] for z in TANGENT_ALTITUDES]
ws.measurement_sensorsInit()
ws.measurement_sensorsAddSensorBuilder(pos=[POS] * len(los), los=los, sensor_builder=builder)

# %% Simulate and plot one spectrum per tangent altitude
ws.measurement_vecFromSensor()
spectra = np.asarray(ws.measurement_sensors[0].reshape(ws.measurement_vec).data)
for z, spectrum in zip(TANGENT_ALTITUDES, spectra):
    plt.plot((freqs - LINE) / 1e6, spectrum, label=f"{z / 1e3:.0f} km")
plt.xscale("symlog", linthresh=0.1)
plt.xlabel("Frequency offset from the line centre [MHz]")
plt.ylabel("Brightness temperature [K]")
plt.legend(title="Tangent altitude")

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
