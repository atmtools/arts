"""The temperature as the data of a model of another key, retrieved through that key

The model gives the temperature from the data of another key, X, and the derivatives of the temperature with respect
to the stored values of X in the same call.  The Jacobian of X through the model, from those derivatives, must be
that of perturbing the stored values of X, through which the model gives other temperatures.  X is stored as the
volume mixing ratio of N2, which is not an absorbing species here, so it affects the radiance only through the model.
"""

import numpy as np
import pyarts3 as pyarts

ws = pyarts.workspace.Workspace()
ws.rte_option = "constant"

line_f0 = 118750348044.712
ws.freq_grid = np.linspace(-20e6, 20e6, 21) + line_f0

ws.abs_speciesSet(species=["O2-66"])
ws.ReadCatalogData()
ws.abs_bandsSelectFrequencyByLine(fmin=40e9, fmax=120e9)
ws.WignerInit()
ws.spectral_propmat_agendaAuto()

ws.surf_fieldPlanet(option="Earth")
ws.surf_field[pyarts.arts.SurfaceKey("t")] = 295.0
ws.atm_fieldRead(toa=120e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)

ws.spectral_rad_transform_operator = "Tb"
ws.spectral_rad_space_agendaSet(option="UniformCosmicBackground")
ws.spectral_rad_surface_agendaSet(option="Blackbody")

# %% X, the input of the model, and the model of the temperature

xkey = pyarts.arts.SpeciesEnum.N2
xalt = np.array([0, 20e3, 40e3, 60e3, 80e3, 100e3, 120e3])
xval = np.array([0.5, 0.45, 0.4, 0.3, 0.35, 0.4, 0.45])


def set_x(values):
    ws.atm_field[xkey] = pyarts.arts.GriddedField3(
        name="X",
        data=values.reshape(-1, 1, 1),
        grid_names=["Altitude", "Latitude", "Longitude"],
        grids=[xalt, [0], [0]],
    )


def model(alt, lat, lon, field, derivatives):
    """T = 220 + 300 X^2, with X linearly interpolated in altitude"""
    x = np.array(field[xkey].data.data).ravel()
    a = np.clip(np.asarray(alt), xalt[0], xalt[-1])
    i = np.clip(np.searchsorted(xalt, a, side="right") - 1, 0, len(xalt) - 2)
    w = (a - xalt[i]) / (xalt[i + 1] - xalt[i])
    xa = (1 - w) * x[i] + w * x[i + 1]

    values = 220 + 300 * xa**2
    if not derivatives:
        return values

    # The Jacobian dT/dX [point, stored value of X]
    jac = np.zeros((len(a), len(xalt)))
    p = np.arange(len(a))
    jac[p, i] = 600 * xa * (1 - w)
    jac[p, i + 1] = 600 * xa * w
    return values, {xkey: jac}


set_x(xval)
ws.atm_field[pyarts.arts.AtmKey.t] = pyarts.arts.AtmModelField(inputs=[xkey], model=model)

# %% The Jacobian of X through the model

ws.measurement_sensors = []
ws.jac_targetsInit()
ws.jac_targetsAddSpeciesVMR(species="N2")
ws.jac_targetsFinalize()

assert [(t.type, t.x_size, t.internal_only) for t in ws.jac_targets.atm] == \
    [(xkey, len(xalt), False), (pyarts.arts.AtmKey.t, 0, True)], \
    "The temperature of the model of the target X is an internal target without a state of its own"

ws.ray_pathGeometric(pos=[100e3, 0, 0], los=[180.0, 0.0], max_stepsize=1000.0)
ws.spectral_radClearskyEmissionModelDerivatives()

rad = np.array(ws.spectral_rad)
jac = np.array(ws.spectral_rad_jac)

# %% The same by perturbing the stored values of X

ws.jac_targetsInit()
ws.jac_targetsFinalize()

ws.spectral_radClearskyEmission()
assert np.allclose(np.array(ws.spectral_rad), rad), "The model gives the same temperatures either way"

DX = 1e-6
jac_perturbed = []
for i in range(len(xval)):
    x = xval.copy()
    x[i] += DX
    set_x(x)
    ws.spectral_radClearskyEmission()
    jac_perturbed.append((np.array(ws.spectral_rad) - rad) / DX)
set_x(xval)
jac_perturbed = np.stack(jac_perturbed, axis=1)  # [f, x], as spectral_rad_jac

scale = np.abs(jac_perturbed).max()
print("max |analytic - perturbed| / max |perturbed|:", np.abs(jac - jac_perturbed).max() / scale)
assert scale > 0, "X affects the radiance through the model"
assert np.allclose(jac, jac_perturbed, rtol=1e-3, atol=1e-4 * scale), "The Jacobian through the model is that of perturbing X"

# %% The same through a sensor, by the EmissionModelDerivatives option of spectral_rad_path_agenda
#
# The Jacobian of the measurement against perturbing X through the Emission option

ws.measurement_sensors = []
ws.measurement_sensorsAddSimple(freq_grid=ws.freq_grid, pos=[100e3, 0, 0], los=[180.0, 0.0])
ws.ray_path_observer_agendaSetGeometric()

ws.jac_targetsInit()
ws.jac_targetsFinalize()
ws.spectral_rad_path_agendaSet(option="Emission")
ws.measurement_vecFromSensor()
y = np.array(ws.measurement_vec)

jac_sensor_perturbed = []
for i in range(len(xval)):
    x = xval.copy()
    x[i] += DX
    set_x(x)
    ws.measurement_vecFromSensor()
    jac_sensor_perturbed.append((np.array(ws.measurement_vec) - y) / DX)
set_x(xval)
jac_sensor_perturbed = np.array(jac_sensor_perturbed).T

ws.jac_targetsInit()
ws.jac_targetsAddSpeciesVMR(species="N2")
ws.jac_targetsFinalize()
ws.spectral_rad_path_agendaSet(option="EmissionModelDerivatives")
ws.measurement_vecFromSensor()
assert np.allclose(np.array(ws.measurement_vec), y), "The model gives the same temperatures either way"

jac_sensor = np.array(ws.measurement_jac)
scale = np.abs(jac_sensor_perturbed).max()
print("sensor: max |analytic - perturbed| / max |perturbed|:", np.abs(jac_sensor - jac_sensor_perturbed).max() / scale)
assert scale > 0, "X affects the measurement through the model"
assert np.allclose(jac_sensor, jac_sensor_perturbed, rtol=1e-3, atol=1e-4 * scale), (
    "The Jacobian of the measurement through the model is that of perturbing X"
)
