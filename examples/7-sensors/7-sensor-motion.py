"""
A limb sounder that moves during its integration.

The satellite flies 7.5 km and its antenna scans 5 km upward in tangent
altitude during each 1 s integration.  The builder samples this motion, so
each measurement element weights several lines of sight.  Notice that the
scanning measurement is the stationary one smeared over the scanned altitudes.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

sensors = pa.arts.sensors
POS = [600e3, 0.0, 0.0]
TANGENT_ALTITUDES = np.arange(20e3, 66e3, 5e3)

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

# %% One channel 300 MHz from the 118.75 GHz oxygen line, looking north
builder = pa.arts.SensorBuilder([sensors.DiracChannel(118.750343e9 + 300e6)])
ell = ws.surf_field.ellipsoid
los = [[180.0 - pa.arts.geodetic.geometric_tangent_zenith(POS, ell, z), 0.0] for z in TANGENT_ALTITUDES]
pos = [POS] * len(los)

# %% Where each integration ends: 7.5 km further north, and 5 km higher in tangent altitude
end_lat = np.degrees(7.5e3 / (ell[0] + POS[0]))
end_pos = [[POS[0], end_lat, POS[2]]] * len(los)
end_los = [[180.0 - pa.arts.geodetic.geometric_tangent_zenith(POS, ell, z + 5e3), 0.0] for z in TANGENT_ALTITUDES]

# %% A stationary sensor, and one sampled at 6 sub-placements along its motion
ws.measurement_sensorsInit()
ws.measurement_sensorsAddSensorBuilder(pos=pos, los=los, sensor_builder=builder, name="stationary")
ws.measurement_sensorsAddSensorBuilder(pos=pos, los=los, sensor_builder=builder, name="scanning",
                                       samples=6, end_pos=end_pos, end_los=end_los)
print(ws.measurement_sensors.report())

# %% Simulate and plot
ws.measurement_vecFromSensor()
stationary, scanning = ws.measurement_sensors.split(ws.measurement_vec)
plt.plot(stationary, TANGENT_ALTITUDES / 1e3, "o-", label="stationary")
plt.plot(scanning, TANGENT_ALTITUDES / 1e3, "s-", label="scanning 5 km upward")
plt.xlabel("Brightness temperature [K]")
plt.ylabel("Tangent altitude at the start of the integration [km]")
plt.legend()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
