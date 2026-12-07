"""
First-order sun scattering has no analytical derivatives, so its methods reject
the Jacobian targets that would need them.  Targets whose derivatives are
computed by perturbation are allowed: manual field targets, and sensor targets,
which are always manual.

The derivatives of a manual temperature target, by
measurement_jacPerturbationFromSensor, are compared with forward simulations
with the temperature field changed by hand.
"""

import numpy as np
import pyarts3 as pyarts

A = pyarts.arts
ws = pyarts.Workspace()

# %% A scattering-only atmosphere at 500 nm, where the sunlight scattered by air dominates

ws.freq_grid = [A.convert.wavelen2freq(500e-9)]
ws.abs_speciesSet(species=[])
ws.abs_bands = A.AbsorptionBands()
ws.spectral_propmat_agendaAuto()

alts = np.array([0.0, 20e3, 40e3, 60e3, 80e3])
T0 = np.array([288.0, 217.0, 250.0, 247.0, 199.0])


def profile(values):
    field = A.GeodeticField3(
        data=A.Tensor3(values.reshape(len(alts), 1, 1)), grids=(alts, [0.0], [0.0])
    )
    return field


def set_temperature(values):
    ws.atm_field["t"] = profile(values)
    ws.atm_field["t"].set_extrapolation(extrapolation="Nearest")


ws.atm_field.top_of_atmosphere = alts[-1]
set_temperature(T0)
ws.atm_field["p"] = profile(101325.0 * np.exp(-alts / 7e3))
ws.atm_field["p"].set_extrapolation(extrapolation="Nearest")

ws.surf_fieldPlanet(option="Earth")
ws.surf_field[A.SurfaceKey("t")] = T0[0]
ws.sunBlackbody()
ws.suns = [ws.sun]
ws.spectral_rad_space_agendaSet(option="SunOrCosmicBackground")
ws.spectral_rad_surface_agendaSet(option="Blackbody")
ws.ray_path_observer_agendaSetGeometric()
ws.spectral_propmat_scat_agendaSet(option="AirSimple")
ws.spectral_rad_observer_agendaSet(option="PathAndRadiance")


@pyarts.arts_agenda(ws=ws, fix=True)
def spectral_rad_path_agenda(ws):
    ws.ray_path_suns_pathFromPathObserver(just_hit=1)
    ws.spectral_radClearskyRayleighScattering()


ws.measurement_sensorsInit()
ws.measurement_sensorsAddSimple(pos=[90e3, 0.0, 0.0], los=[180.0, 0.0])
ws.measurement_sensorsAddSimple(pos=[90e3, 0.0, 0.0], los=[150.0, 30.0])

# %% Reference: forward simulations with the temperature changed by hand

D = 1.0

ws.jac_targetsInit()
ws.jac_targetsFinalize()
ws.measurement_vecFromSensor()
y0 = np.array(ws.measurement_vec)

reference = np.empty((len(y0), len(T0)))
for k in range(len(T0)):
    T = T0.copy()
    T[k] += D
    set_temperature(T)
    ws.measurement_vecFromSensor()
    reference[:, k] = (np.array(ws.measurement_vec) - y0) / D
set_temperature(T0)

assert np.all(reference != 0), "Every level must change the scattered sunlight"

# %% A manual temperature target is perturbed

ws.jac_targetsInit()
ws.jac_targetsAddTemperature()
ws.jac_targetsFinalize()
ws.jac_targetsSetManualAtmTarget(key="t", d=D)

target = ws.jac_targets.atm[0]
assert target.x_size == len(T0)

ws.measurement_vecFromSensor()
assert np.array_equal(ws.measurement_vec, y0), "Jacobian targets changed the measurement"
ws.measurement_jacPerturbationFromSensor()

J = np.array(ws.measurement_jac)[:, target.x_start : target.x_start + target.x_size]
assert np.allclose(J, reference, rtol=1e-10, atol=0), np.abs(J - reference).max()

# %% A sensor target is always manual, so it is allowed

ws.jac_targetsInit()
ws.jac_targetsAddSensorFrequencyPolyOffset(sensor_elem=0, d=1e10)
ws.jac_targetsFinalize()

ws.measurement_vecFromSensor()
assert np.array_equal(ws.measurement_vec, y0), "Jacobian targets changed the measurement"
ws.measurement_jacPerturbationFromSensor()

J = np.array(ws.measurement_jac)
assert J[0, 0] != 0, "The offset of the first sensor must change its measurement"
assert J[1, 0] == 0, "The offset of the first sensor must not change the second sensor"

# %% An analytical temperature target is rejected

ws.jac_targetsInit()
ws.jac_targetsAddTemperature()
ws.jac_targetsFinalize()

try:
    ws.measurement_vecFromSensor()
except RuntimeError:
    pass
else:
    raise AssertionError("First-order sun scattering must reject analytical temperature targets")
