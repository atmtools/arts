import matplotlib.pyplot as plt
import pyarts3 as pyarts
import numpy as np

ws = pyarts.Workspace()

ws.disort_settings_agendaSubsurfaceSetup()

ws.freq_grid = np.linspace(1, 2, 11)

z = np.linspace(0, -3, 6)
tf = pyarts.arts.GeodeticField3(
    grids=[z[::-1], [0], [0]],
    grid_names=["altitude", "latitude", "longitude"],
    data=np.linspace(200, 400, len(z)).reshape(len(z), 1, 1)
)

ws.surf_fieldEarth()
ws.surf_field["t"] = tf.max()

ws.subsurf_field.bottom_depth = min(z)
ws.subsurf_field['scalar absorption'] = 5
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


@pyarts.arts_agenda(ws=ws, fix=False)
def spectral_rad_surface_agenda(ws):
    ws.spectral_radSubsurfaceDisortEmission(depth_profile=z)
    ws.spectral_rad_jacEmpty()


ws.oemInit()
ws.oemAddSubsurface(target="t", matrix=np.diag(1e-1 * np.ones_like(z)))
ws.jac_targetsSetManualSubsurfaceTarget(key="t", d=0.1)

pos = [0, 0, 0]
los = [120.0, 0.0]

ws.fourier_mode_dimension = 1
ws.legendre_polynomial_dimension = 1
ws.quadrature_dimension = 10

ws.measurement_sensorsSimple(pos=pos, los=los, pol="RC")

ws.jac_targetsFinalize()

ws.measurement_vecFromSensor()

noise = .01
epp = np.random.normal(0, noise, len(ws.freq_grid))
ws.measurement_vec += epp
ws.subsurf_field["t"].data += 20

ws.oem.model_state_vec = []

ws.model_state_vecFromData()
ws.oemSetApriori()
ws.oemSetMeasurement()
ws.oemMeasurementCovmatConstant(value=noise**2)
ws.oemFinalizeDiagonal()

ws.oemCalc(settings="gn")

plt.figure(figsize=(8, 8))

z = tf.grids[0]
plt.subplot(3, 1, 1)
plt.plot(ws.oem.model_state_vec, z, label="fitted")
plt.plot(ws.oem.model_state_vec_apriori, z, label="apriori")
plt.plot(ws.oem.model_state_vec_apriori-20, z, label="true")
plt.legend()

ws.oemAveragingKernelCalc()

plt.subplot(3, 2, 3)
plt.plot(ws.oem.measurement_averaging_kernel, z)
plt.plot(ws.oem.measurement_averaging_kernel @ np.ones_like(z), z, "k")

plt.subplot(3, 2, 4)
plt.plot(ws.oem.measurement_averaging_kernel.T, z)
plt.plot(ws.oem.measurement_averaging_kernel.T @ np.ones_like(z), z, "k")

plt.subplot(3, 1, 3)
plt.plot(ws.freq_grid, ws.oem.measurement_vec, label="meas")
plt.plot(ws.freq_grid, ws.oem.measurement_vec_fit, label="fitted")
plt.plot(ws.freq_grid, ws.oem.measurement_vec - epp, "k:", label="true")
plt.legend()

plt.tight_layout()
