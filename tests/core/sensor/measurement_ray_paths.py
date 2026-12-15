"""
measurement_vecFromRayPaths and measurement_jacPerturbationFromRayPaths along the paths of
measurement_ray_pathsFromSensor simulate what measurement_vecFromSensor and measurement_jacPerturbationFromSensor
simulate, with spectral_rad_path_agenda along the cached paths in place of spectral_rad_observer_agenda computing each
path and then calling it: the same radiative transfer by another route.  A path of an observer above the atmosphere
starts where its line of sight enters it, one of an observer inside at the observer.  The paths stay valid when a field
that does not move them changes, which is what they are cached for.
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
ws.spectral_rad_transform_operator = "Tb"
ws.ray_path_observer_agendaSetGeometric()

ws.measurement_sensorsSimpleGaussian(freq_grid=f, std=1, pos=[300e3, 0, 0], los=[150.0, 30.0], pol="I")
ws.measurement_sensorsAddSimple(freq_grid=f, pos=[10e3, 5.0, 10.0], los=[40.0, 70.0])

ws.jac_targetsInit()
ws.jac_targetsAddTemperature()
ws.jac_targetsAddSurface(target="t")
ws.jac_targetsFinalize()
ws.jac_targetsSetManualSurfaceTarget(key="t", d=1.0)

ws.measurement_ray_pathsFromSensor()
assert ws.measurement_ray_paths[0][0][0].pos[0] == 100e3, "A path from above starts where it enters the atmosphere"
assert ws.measurement_ray_paths[1][0][0].pos[0] == 10e3, "A path from inside starts at its observer"


def by_agenda():
    ws.measurement_vecFromSensor()
    ws.measurement_jacPerturbationFromSensor()
    return np.array(ws.measurement_vec), np.array(ws.measurement_jac)


def by_paths():
    ws.measurement_vecFromRayPaths()
    ws.measurement_jacPerturbationFromRayPaths()
    return np.array(ws.measurement_vec), np.array(ws.measurement_jac)


# The paths filled where a step is optically too thick are cached with their added points, so both routes use them
ws.freq_grid = f
ws.alt_grid = np.linspace(0, 100e3, 101)
ws.lat = 0.0
ws.lon = 0.0
ws.absorption_estimate_operatorFromAltitude()

npoints = []
for option in (0.0, 0.1):
    ws.ray_path_observer_agendaSetGeometric(max_tau=option, min_stepsize=10.0)
    ws.measurement_ray_pathsFromSensor()
    npoints.append(sum(len(path) for paths in ws.measurement_ray_paths for path in paths))
    for kernel_case in range(2):
        if kernel_case == 1:
            # The cached paths are those of the atmosphere before; a temperature does not move a geometric path
            ws.atm_field["t"].data.data[:] += 5.0
        y_agenda, J_agenda = by_agenda()
        y_paths, J_paths = by_paths()
        assert np.any(J_agenda != 0)
        assert np.allclose(y_paths, y_agenda, rtol=1e-12, atol=0), (option, np.abs(y_paths - y_agenda).max())
        assert np.allclose(J_paths, J_agenda, rtol=1e-10, atol=1e-14), (option, np.abs(J_paths - J_agenda).max())

assert npoints[1] > npoints[0], f"The filling by absorption must add points, the paths have {npoints} points"
