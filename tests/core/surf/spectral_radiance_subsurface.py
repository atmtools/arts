import matplotlib.pyplot as plt
import pyarts3 as pyarts
import numpy as np

ws = pyarts.Workspace()

ws.disort_settings_agendaSubsurfaceSetup()

ws.freq_grid = [100e9]

z = np.linspace(0, -30, 101)
tf = pyarts.arts.GeodeticField3(
    grids=[z[::-1], [0], [0]],
    grid_names=["altitude", "latitude", "longitude"],
    data=np.linspace(200, 400, len(z)).reshape(len(z), 1, 1)
)

ws.surf_fieldEarth()

ws.subsurf_field.bottom_depth = min(z)
ws.subsurf_field['scalar absorption'] = 0.5
ws.subsurf_field['scalar ssa'] = 0.9
ws.subsurf_field["t"] = tf
ws.subsurf_field["t"].alt_low = "Linear"
ws.subsurf_field["t"].alt_upp = "Linear"

NQUAD = 40

ws.spectral_rad_transform_operator = "Tb"

ws.abs_species = []
ws.abs_bands = {}
ws.spectral_propmat_agendaAuto()
ws.spectral_rad_path_agendaSet(option="Emission")
ws.ray_path_observer_agendaSetGeometric()
ws.atm_fieldInit(toa=0.0)



ws.ray_point.pos = [0, 0, 0]
ws.ray_point.los = [0, 0]

zas = np.linspace(0, 180, 30)
data = []
radiance = []
scale = 0.0
for za in zas:
    ws.ray_point.los[0] = za
    ws.spectral_radSubsurfaceDisortEmission(fourier_mode_dimension=1,
                                                 legendre_polynomial_dimension=1,
                                                 quadrature_dimension=NQUAD,
                                                 depth_profile=z)
    radiance.append(ws.spectral_rad[0, 0])
    scale = max(scale, np.abs(ws.disort_spectral_rad_field.data).max())
    ws.spectral_radApplyForwardUnit()

    data.append(ws.spectral_rad[0, 0])
data = np.array(data)
radiance = np.array(radiance)

plt.plot(zas, data)

# The radiance travelling down at the surface is the cosmic background that
# comes in at the top.  DISORT returns it as a sum of NQUAD homogeneous terms of
# about the field's size, so rounding leaves at most a few ulp of the field per
# term.
h, k, c = 6.62607015e-34, 1.380649e-23, 299792458.0
f = 100e9
background = 2 * h * f**3 / c**2 / np.expm1(h * f / (k * 2.725))
down = zas > 90
np.testing.assert_allclose(radiance[down], background, rtol=0, atol=NQUAD * np.finfo(float).eps * scale)

# The deeper medium is warmer, so radiation travelling up gets colder the more
# slanted it is
assert np.all(np.sort(data[~down]) == data[~down][::-1])
