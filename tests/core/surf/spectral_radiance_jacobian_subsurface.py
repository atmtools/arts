import matplotlib.pyplot as plt
import pyarts3 as pyarts
import numpy as np

ws = pyarts.Workspace()

ws.disort_settings_agendaSubsurfaceSetup()

ws.freq_grid = [100e9]

z = np.linspace(0, -30, 401)
tf = pyarts.arts.GeodeticField3(
    grids=[z[::-1], [0], [0]],
    grid_names=["altitude", "latitude", "longitude"],
    data=np.linspace(200, 400, len(z)).reshape(len(z), 1, 1)
)

ws.surf_fieldEarth()

ws.subsurf_field.bottom_depth = min(z)
ws.subsurf_field['scalar absorption'] = 3
ws.subsurf_field['scalar ssa'] = 0.99
ws.subsurf_field["t"] = tf
ws.subsurf_field["t"].alt_low = "Linear"
ws.subsurf_field["t"].alt_upp = "Linear"

NQUAD = 40

ws.spectral_rad_transform_operatorSet(option="Tb")

ws.abs_species = []
ws.abs_bands = {}
ws.spectral_propmat_agendaAuto()
ws.spectral_rad_observer_agendaSet(option="Emission")
ws.ray_path_observer_agendaSetGeometric()
ws.atm_fieldInit(toa=0.0)

ws.fourier_mode_dimension = 1
ws.legendre_polynomial_dimension = 1
ws.quadrature_dimension = NQUAD


@pyarts.arts_agenda(ws=ws, fix=False)
def spectral_rad_surface_agenda(ws):
    ws.spectral_radSubsurfaceDisortEmission(depth_profile=z)
    ws.spectral_rad_jacEmpty()


ws.measurement_sensorsSimple(pos=[0, 0, 0], los=[180, 0])

D = 0.1
ws.jac_targetsInit()
ws.jac_targetsAddSubsurface(target="t")
ws.jac_targetsFinalize()
ws.jac_targetsSetManualSubsurfaceTarget(key="t", d=D)

ws.measurement_vecFromSensor()
ws.measurement_jacPerturbationFromSensor()

y = np.array(ws.measurement_vec)
j = np.array(ws.measurement_jac).flatten()
plt.semilogx(j, tf.grids[0])
print(y)

# The emission is nearly linear in temperature, so changing the temperature
# at all depths changes the measurement by the sum of the derivatives
ws.subsurf_field["t"].data += D
ws.measurement_vecFromSensor()
change = (np.array(ws.measurement_vec) - y) / D
assert np.allclose(change, j.sum(), rtol=1e-4), (change, j.sum())
