"""
An antenna pattern: each measurement element weights many lines of sight.

A nadir-looking radiometer flies across a coastline between a cold sea and a
warm land.  A pencil beam sees a sharp step, while a Gaussian beam with a
20 km wide footprint averages over its lines of sight and smooths the step.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

sensors = pa.arts.sensors

ws = pa.Workspace()
pa.data.download()

# %% Cheap absorption and a tropical atmosphere
ws.abs_speciesSet(species=["O2-PWR98", "H2O-PWR98"])
ws.ReadCatalogData()
ws.spectral_propmat_agendaAuto()
ws.surf_fieldPlanet(option="Earth")
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.ray_path_observer_agendaSetGeometric()
ws.spectral_rad_transform_operatorSet(option="Tb")

# %% A coastline at longitude 0: sea at 280 K to the west, land at 300 K to the east
ws.surf_field["t"] = pa.arts.GeodeticField2(data=[[280.0, 300.0]], grid_names=["lat", "lon"],
                                            grids=[[0.0], [-1e-4, 1e-4]])
ws.surf_field["t"].set_extrapolation("Nearest")

# %% A pencil beam and a Gaussian beam of 1.4 degrees half-power width, sampled on rings around the boresight
std = 1.4 / (2 * np.sqrt(2 * np.log(2)))
gaussian = sensors.GaussianAntenna(np.linspace(0, 3 * std, 7), std, azi_grid_size=8)
channel = [sensors.DiracChannel(31.4e9)]

# %% Both instruments nadir-looking from 817 km, at positions across the coast
lon = np.linspace(-0.5, 0.5, 21)
pos = [[817e3, 0.0, x] for x in lon]
los = [[180.0, 0.0]] * len(lon)
ws.measurement_sensorsInit()
for antenna in [sensors.PencilBeamAntenna(), gaussian]:
    builder = pa.arts.SensorBuilder(channel, antenna)
    ws.measurement_sensorsAddSensorBuilder(pos=pos, los=los, sensor_builder=builder)
print(ws.measurement_sensors.report())

# %% Simulate and plot
ws.measurement_vecFromSensor()
pencil, beam = ws.measurement_sensors.split(ws.measurement_vec)
x = np.radians(lon) * ws.surf_field.ellipsoid[0] / 1e3
plt.plot(x, pencil, "o-", label="pencil beam")
plt.plot(x, beam, "s-", label="Gaussian beam")
plt.xlabel("Distance from the coast [km]")
plt.ylabel("Brightness temperature [K]")
plt.legend()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
