"""
The Jacobian of a sensor frequency offset across the 118.75 GHz oxygen line.

jac_targetsAddSensorFrequencyPolyOffset adds a polynomial frequency shift of
the sensor channels.  Sensor targets are always computed by perturbation, in
measurement_jacPerturbationFromSensor.  The constant shift matters most on the
steep flanks of the line core; the stretch vanishes at the grid centre, where
the line is.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

ws = pa.Workspace()
pa.data.download()

# %% Line absorption, atmosphere, surface and path
ws.abs_speciesSet(species=["O2-66"])
ws.ReadCatalogData()
ws.abs_bandsSelectFrequencyByLine(fmin=118e9, fmax=119e9)
ws.spectral_propmat_agendaAuto()
ws.surf_fieldPlanet(option="Earth")
ws.surf_field[pa.arts.SurfaceKey("t")] = 300.0
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.ray_path_observer_agendaSetGeometric()
ws.spectral_rad_transform_operatorSet(option="Tb")

# %% A nadir-looking spectrometer with Gaussian channels of 100 kHz width
f0 = 118750348044.712
freqs = f0 + np.linspace(-10e6, 10e6, 81)
ws.measurement_sensorsSimpleGaussian(freq_grid=freqs, std=100e3, pos=[100e3, 0, 0], los=[180, 0])

# %% A linear frequency offset: a constant shift and a stretch, perturbed by 1 kHz
ws.jac_targetsInit()
ws.jac_targetsAddSensorFrequencyPolyOffset(sensor_elem=0, polyorder=1, d=1e3)
ws.jac_targetsFinalize()
ws.measurement_vecFromSensor()
ws.measurement_jacPerturbationFromSensor()

# %% Plot the spectrum and the two Jacobian columns
df = (freqs - f0) / 1e6
fig, axs = plt.subplots(2, 1, figsize=(6, 6), sharex=True)
axs[0].plot(df, ws.measurement_vec, ".-")
axs[0].set_ylabel("Brightness temperature [K]")
axs[1].plot(df, ws.measurement_jac[:, 0] * 1e6, label="Constant shift")
axs[1].plot(df, ws.measurement_jac[:, 1] * 1e6, label="Linear stretch")
axs[1].set(xlabel="Frequency offset from line centre [MHz]", ylabel="Jacobian [K/MHz]")
axs[1].legend()
fig.tight_layout()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
