"""
Manual targets have their derivatives computed by perturbing their field in
measurement_jacPerturbationFromSensor.  The derivatives are with regards to the
field, as the analytical ones are, so the two must agree, also after
measurement_jacTransformations has turned them into derivatives with regards
to the model state.  Overlapping targets share the model state of the target
they overlap, so they must be perturbed with it.
"""

import pyarts3 as pyarts
import numpy as np

NF = 21
line_f0 = 118750348044.712
f = np.linspace(-5e6, 5e6, NF) + line_f0

ws = pyarts.workspace.Workspace()
ws.abs_speciesSet(species=["O2-66"])
ws.ReadCatalogData()
ws.abs_bandsSelectFrequencyByLine(fmin=118e9, fmax=119e9)
ws.WignerInit()
ws.spectral_propmat_agendaAuto()
ws.surf_fieldPlanet(option="Earth")
ws.surf_field[pyarts.arts.SurfaceKey("t")] = 295.0
ws.atm_fieldRead(
    toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1
)
ws.spectral_rad_transform_operatorSet(option="Tb")
ws.ray_path_observer_agendaSetGeometric()
ws.measurement_sensorsSimpleGaussian(
    freq_grid=f, std=1, pos=[100e3, 0, 0], los=[180.0, 0.0], pol="I"
)


def jacobian(manual):
    ws.jac_targetsInit()
    ws.jac_targetsAddTemperature()
    ws.jac_targetsAddSurface(target="t")
    ws.jac_targetsAddSpeciesVMR(species="O2")
    ws.jac_targetsFinalize()
    ws.jac_targetsToggleLogarithmicAtmTarget(key="O2")
    if manual:
        ws.jac_targetsSetManualAtmTarget(key="t", d=1e-3)
        # The line is opaque, so the surface is seen weakly and needs a large step
        ws.jac_targetsSetManualSurfaceTarget(key="t", d=1.0)
        ws.jac_targetsSetManualAtmTarget(key="O2", d=1e-7)
    ws.model_state_vecFromData()
    ws.measurement_vecFromSensor()
    ws.measurement_jacPerturbationFromSensor()
    ws.measurement_jacTransformations()
    return np.array(ws.measurement_vec), np.array(ws.measurement_jac)


y_analytical, J_analytical = jacobian(False)
y_manual, J_manual = jacobian(True)

assert np.array_equal(y_analytical, y_manual), "Perturbation changed the measurement"

blocks = {
    "temperature": ws.jac_targets.atm[0],
    "surface temperature": ws.jac_targets.surf[0],
    "logarithmic O2": ws.jac_targets.atm[1],
}
for name, target in blocks.items():
    assert target.manual, name
    cols = slice(target.x_start, target.x_start + target.x_size)
    reference = J_analytical[:, cols]
    scale = np.abs(reference).max()
    assert scale > 0, f"{name}: no derivative"
    err = np.abs(J_manual[:, cols] - reference).max() / scale
    assert err < 1e-3, f"{name}: manual and analytical derivatives differ by {err}"

# %% An overlapping wind field is perturbed as one magnitude

alts = [0.0, 50e3, 100e3]
for key, scl in (("wind_u", 1.0), ("wind_v", -2.0), ("wind_w", 0.5)):
    data = pyarts.arts.Tensor3(np.array([1.0, 2.0, 3.0]).reshape(3, 1, 1) * scl)
    ws.atm_field[key] = pyarts.arts.GeodeticField3(
        data=data, grids=(alts, [0.0], [0.0])
    )
    ws.atm_field[key].set_extrapolation(extrapolation="Nearest")
ws.atm_fieldAbsoluteWindField()

D = 0.1
ws.jac_targetsInit()
ws.jac_targetsAddWindField(component="u")
ws.jac_targetsAddOverlappingWindField()
ws.jac_targetsFinalize()
ws.jac_targetsSetManualAtmTarget(key="wind_u", d=D)

ws.measurement_vecFromSensor()
y0 = np.array(ws.measurement_vec)
ws.measurement_jacPerturbationFromSensor()
J = np.array(ws.measurement_jac)
assert np.any(J != 0)

# The same perturbations through the shared model state
ws.model_state_vecInit()
ws.model_state_vecFromAtmosphere()
x0 = np.array(ws.model_state_vec)
reference = np.empty_like(J)
for k in range(len(x0)):
    x = x0.copy()
    x[k] += D
    ws.model_state_vec = x
    ws.atm_fieldFromModelState(model_state_targets=ws.jac_targets)
    ws.measurement_vecFromSensor()
    reference[:, k] = (np.array(ws.measurement_vec) - y0) / D
assert np.allclose(J, reference, rtol=1e-10, atol=0), np.abs(J - reference).max()
