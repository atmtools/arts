"""
A double-sideband heterodyne receiver around the 183 GHz water vapour line.

The channels are defined on the intermediate-frequency (IF) axis behind a local
oscillator (LO) at 183.31 GHz.  The receiver maps each IF channel to two pass
bands, one in each sideband, so a channel measures the mean of both.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

sensors = pa.arts.sensors
LO = 183.31e9
POS = [817e3, 0.0, 0.0]
LOS = [180.0, 0.0]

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
ws.spectral_rad_transform_operatorSet(option="Tb")

# %% Three IF channels, at 1, 3 and 7 GHz, behind the LO and a bandpass filter
spectrometer = sensors.Spectrometer([sensors.BoxChannel(0.75e9, 1.25e9, 5),
                                     sensors.BoxChannel(2.5e9, 3.5e9, 5),
                                     sensors.BoxChannel(6e9, 8e9, 5)])
receiver = sensors.HeterodyneFrequencyRange(LO, [LO - 8.5e9, LO + 8.5e9])
builder = pa.arts.SensorBuilder(sensors.PencilBeamAntenna(), spectrometer, receiver)

# %% Simulate the channels from a nadir-looking satellite
ws.measurement_sensorsInit()
ws.measurement_sensorsAddSensorBuilder(pos=[POS], los=[LOS], sensor_builder=builder)
ws.measurement_vecFromSensor()

# %% Simulate the spectrum the receiver sees, for comparison
ws.freq_grid = np.linspace(174e9, 193e9, 191)
ws.spectral_rad_observer_agendaExecute(obs_pos=POS, obs_los=LOS)
ws.spectral_radApplyUnitFromSpectralRadiance()

# %% Plot each channel's value over both of its pass bands
plt.plot(ws.freq_grid / 1e9, ws.spectral_rad[:, 0], "k", lw=0.8, label="spectrum")
for channel, tb, color in zip(builder.channels, ws.measurement_vec, ["C0", "C1", "C2"]):
    for band in channel.response:
        plt.plot(band.grids[0] / 1e9, [tb] * band.grids[0].size, color, lw=4)
plt.axvline(LO / 1e9, color="gray", ls=":", label="LO")
plt.xlabel("Frequency [GHz]")
plt.ylabel("Brightness temperature [K]")
plt.legend()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
