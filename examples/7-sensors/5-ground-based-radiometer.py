"""
An uplooking radiometer at the surface, with seven channels across the 22 GHz
water vapour line, observing at three elevation angles.

Notice the line in the spectra, and that the sky gets brighter towards the
horizon as the path through the humid lower atmosphere gets longer.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

sensors = pa.arts.sensors
ELEVATIONS = [90.0, 30.0, 19.5]

ws = pa.Workspace()
pa.data.download()

# %% Cheap absorption and a tropical atmosphere
ws.abs_speciesSet(species=["O2-PWR98", "H2O-PWR98"])
ws.ReadCatalogData()
ws.spectral_propmat_agendaAuto()
ws.surf_fieldPlanet(option="Earth")
ws.surf_field["t"] = 300.0
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.ray_path_observer_agendaSetGeometric()
ws.spectral_rad_space_agendaSet(option="UniformCosmicBackground")
ws.spectral_rad_transform_operatorSet(option="Tb")

# %% Seven channels of 230 MHz bandwidth between 22 and 32 GHz
centres = [22.24e9, 23.04e9, 23.84e9, 25.44e9, 26.24e9, 27.84e9, 31.40e9]
builder = pa.arts.SensorBuilder([sensors.BoxChannel(f - 115e6, f + 115e6, 3) for f in centres])

# %% The radiometer at the surface, one placement per elevation angle (zenith angle = 90 - elevation)
los = [[90.0 - e, 0.0] for e in ELEVATIONS]
ws.measurement_sensorsInit()
ws.measurement_sensorsAddSensorBuilder(pos=[[0.0, 0.0, 0.0]] * len(los), los=los, sensor_builder=builder)

# %% Simulate and plot one spectrum per elevation
ws.measurement_vecFromSensor()
spectra = np.asarray(ws.measurement_sensors[0].reshape(ws.measurement_vec).data)
for e, spectrum in zip(ELEVATIONS, spectra):
    plt.plot(np.array(centres) / 1e9, spectrum, "o-", label=f"{e:.1f}°")
plt.xlabel("Channel frequency [GHz]")
plt.ylabel("Brightness temperature [K]")
plt.legend(title="Elevation")

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
