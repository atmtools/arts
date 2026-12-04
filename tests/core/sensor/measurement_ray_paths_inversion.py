"""
The RayPaths options of measurement_inversion_agenda simulate what the options of the same kernel without them
simulate, along the paths of measurement_ray_paths instead of the paths of spectral_rad_observer_agenda: the same
radiative transfer by another route.  The fitted measurement and its Jacobian must agree for every kernel, at two
model states with the same cached paths, since the retrieved quantities do not move them.  The targets cover all the
derivatives that the agenda puts together: an analytical atmospheric one, a manual surface one, a sensor frequency
offset of the second sensor, which simulates only that sensor along only its paths, and a polynomial error.

The cached paths are coarse, only where each path enters the atmosphere and where it ends, while
ray_path_observer_agenda gives finer paths when the options of the other kernels run, so the RayPaths options must
agree with those along the coarse paths, and differ from those along the finer paths, which they do not use.
"""

import numpy as np
import pyarts3 as pyarts

NF = 11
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
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.spectral_rad_transform_operatorSet(option="Tb")
ws.max_stepsize = 1e3
ws.ray_path_observer_agendaSetGeometric(max_step_option="None")
coarse = pyarts.arts.Agenda(ws.ray_path_observer_agenda)
ws.ray_path_observer_agendaSetGeometric()
fine = pyarts.arts.Agenda(ws.ray_path_observer_agenda)

ws.measurement_sensorsSimpleGaussian(freq_grid=f, std=1, pos=[300e3, 0, 0], los=[150.0, 30.0], pol="I")
ws.measurement_sensorsAddSimple(freq_grid=f, pos=[10e3, 5.0, 10.0], los=[40.0, 70.0])

ws.jac_targetsInit()
ws.jac_targetsAddTemperature()
ws.jac_targetsAddSurface(target="t")
ws.jac_targetsAddSensorFrequencyPolyOffset(sensor_elem=1, d=1e3, polyorder=1)
ws.jac_targetsAddErrorPolyFit(t=np.linspace(-1.0, 1.0, NF), sensor_elem=0, polyorder=1)
ws.jac_targetsFinalize()
ws.jac_targetsSetManualSurfaceTarget(key="t", d=1.0)
ws.model_state_targets = ws.jac_targets
ws.model_state_vecFromData()
x0 = np.array(ws.model_state_vec)

ws.ray_path_observer_agenda = coarse
ws.measurement_ray_pathsFromSensor()


def fit(option, x):
    ws.measurement_inversion_agendaSet(option=option)
    ws.model_state_vec = x
    ws.inversion_iterate_agendaExecute()
    return np.array(ws.measurement_vec_fit), np.array(ws.measurement_jac)


# A second state: warmer by 2 K everywhere, the sensor frequencies offset, and an error offset and slope
x1 = x0.copy()
for target in ws.jac_targets.atm:
    x1[target.x_start : target.x_start + target.x_size] += 2.0
x1[ws.jac_targets.sensor[0].x_start] += 5e3
x1[ws.jac_targets.error[0].x_start : ws.jac_targets.error[0].x_start + 2] += [0.5, -0.25]

for kernel in ("LowMemory", "HighPerformance", "Indexed"):
    for x in (x0, x1):
        ws.ray_path_observer_agenda = fine
        y_paths, J_paths = fit(f"{kernel}RayPaths", x)
        y_fine, _ = fit(kernel, x)
        ws.ray_path_observer_agenda = coarse
        y_agenda, J_agenda = fit(kernel, x)
        assert np.any(J_agenda != 0)
        assert np.allclose(y_paths, y_agenda, rtol=1e-12, atol=0), (kernel, np.abs(y_paths - y_agenda).max())
        assert np.allclose(J_paths, J_agenda, rtol=1e-10, atol=1e-14), (kernel, np.abs(J_paths - J_agenda).max())
        assert np.abs(y_fine - y_paths).max() > 1e-3, (kernel, np.abs(y_fine - y_paths).max())
