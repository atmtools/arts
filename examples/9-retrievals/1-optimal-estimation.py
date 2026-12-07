"""
A synthetic optimal estimation retrieval of a temperature profile.

The measurement is simulated in the tropical atmosphere with added noise, and
retrieved starting from an a priori temperature 5 K warmer than the truth.
Notice that the retrieval follows the truth only where the averaging kernels
peak; elsewhere it stays at the a priori.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

ws = pa.Workspace()
pa.data.download()

# %% Absorption, true atmosphere, surface, path and a nadir-looking sensor
ws.abs_speciesSet(species=["O2-PWR98", "H2O-PWR98"])
ws.ReadCatalogData()
ws.spectral_propmat_agendaAuto()
ws.surf_fieldPlanet(option="Earth")
ws.surf_field[pa.arts.SurfaceKey("t")] = 300.0
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.ray_path_observer_agendaSetGeometric()
ws.spectral_rad_transform_operatorSet(option="Tb")
freqs = np.array([50.3, 52.8, 53.75, 54.4, 54.9, 55.5, 56.0, 57.6]) * 1e9
ws.measurement_sensorsSimple(freq_grid=freqs, pos=[300e3, 0, 0], los=[180, 0])

# %% The synthetic measurement: the true state plus 0.3 K noise
noise = 0.3
ws.measurement_vecFromSensor()
ws.measurement_vec += np.random.default_rng(1).normal(0, noise, len(freqs))

# %% Replace the true temperature by the a priori one, 5 K warmer
z = ws.atm_field["t"].data.grids[0] / 1e3
t_true = ws.atm_field["t"].data.data.flatten()
prior = pa.arts.AtmData(ws.atm_field["t"])
field = prior.data
field.data = np.array(field.data) + 5.0
prior.data = field
ws.atm_field["t"] = prior

# %% Retrieve temperature, with a 5 K a priori standard deviation at each level
ws.oemInit()
ws.oemAddTemperature(matrix=np.diag(np.full(len(z), 5.0**2)))
ws.jac_targetsFinalize()
ws.model_state_vecFromData()
ws.oemSetApriori()
ws.oemSetMeasurement()
ws.oemMeasurementCovmatConstant(value=noise**2)
ws.oemFinalizeDiagonal()
ws.oemCalc()

# %% Averaging kernel, degrees of freedom, smoothing and observation errors
ws.oemAveragingKernelCalc()
ws.oemSmoothingErrorCalc()
ws.oemObservationErrorCalc()
A = np.array(ws.oem.measurement_averaging_kernel)
print(f"Degrees of freedom for signal: {np.trace(A):.2f} from {len(freqs)} channels")
assert np.trace(A) <= len(freqs), "A measurement cannot constrain more than it has channels"

# %% Plot the profiles, the averaging kernels and the errors
fig, axs = plt.subplots(1, 3, figsize=(12, 5), sharey=True)
axs[0].plot(t_true, z, "k", label="Truth")
axs[0].plot(ws.oem.model_state_vec_apriori, z, "--", label="A priori")
axs[0].plot(ws.oem.model_state_vec, z, label="Retrieved")
axs[0].set(xlabel="Temperature [K]", ylabel="Altitude [km]", xlim=(180, 310), ylim=(0, 50))
axs[0].legend()
axs[1].plot(A.T, z, lw=0.8)
axs[1].set(xlabel="Averaging kernel rows [K/K]")
for name in ["smoothing_error_covmat", "observation_error_covmat"]:
    axs[2].plot(np.sqrt(np.diag(getattr(ws.oem, name))), z, label=name)
axs[2].set(xlabel="Standard deviation [K]")
axs[2].legend()
fig.tight_layout()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
