import matplotlib.pyplot as plt
import pyarts3 as pyarts
import numpy as np

ws = pyarts.Workspace()

ws.disort_settings_agendaSubsurfaceSetup()

ws.freq_grid = [100e9]

ws.ray_point.pos = [0, 0, 0]
ws.ray_point.los = [0, 0]

ws.surf_fieldEarth()
ws.surf_field['t'] = 100

z = np.linspace(0, -30, 101)
tf = pyarts.arts.GeodeticField3(
    grids=[z[::-1], [0], [0]],
    grid_names=["altitude", "latitude", "longitude"],
    data=np.linspace(200, 400, len(z)).reshape(len(z), 1, 1)
)

ws.subsurf_field.bottom_depth = min(z)
ws.subsurf_field['scalar absorption'] = .5
ws.subsurf_field['scalar ssa'] = .9
ws.subsurf_field["t"] = tf
ws.subsurf_field["t"].alt_low = "Linear"
ws.subsurf_field["t"].alt_upp = "Linear"

NQUAD = 40
ws.disort_spectral_rad_fieldDepthProfile(
    fourier_mode_dimension=1,
    legendre_polynomial_dimension=1,
    quadrature_dimension=NQUAD,
    depth_profile=z
)

# Nothing comes in at the top, so the radiance travelling down at the surface
# is zero.  It is a sum of NQUAD homogeneous terms of about the field's size,
# so rounding leaves at most a few ulp of the field per term.
field = ws.disort_spectral_rad_field
zen = np.array(field.zen_grid)
radiance = np.array(field.data)[0, 0, 0]  # the surface level: [zenith]
EPS = np.finfo(float).eps
assert np.all(np.abs(radiance[zen > 90]) <= NQUAD * EPS * np.abs(field.data).max())

ws.spectral_rad_transform_operator = "Tb"
ws.disort_spectral_rad_fieldApplyUnit()

# The deeper medium is warmer, so radiation travelling up gets colder the more
# slanted it is.  The angles stop at the last upward stream, beyond which the
# interpolation reaches the zero downward radiance.
zas = np.linspace(0, zen[zen < 90].max(), 361)
data = []
for za in zas:
    ws.ray_point.los = [za, 0]
    ws.spectral_radFromDisort()
    data.append(ws.spectral_rad[0, 0])
data = np.array(data)
plt.plot(zas, data)

assert np.all(np.sort(data) == data[::-1])
