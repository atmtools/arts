"""
The DISORT radiance field has the radiances at every level, the top included.

In a non-scattering, semi-infinite medium of absorption coefficient a whose
temperature grows linearly with depth d, T = T0 + g d, the upward brightness
temperature at depth d in a direction of cosine mu is T(d) + g mu / a.  The
Planck function is close enough to linear in temperature at 10 GHz that this
holds far below a micro-kelvin.  The subsurface here has no reflecting
interface, and it is deep enough that its bottom does not matter above 20 m.
"""

import numpy as np
import pyarts3 as pyarts

T0 = 200.0  # K
G = 2.0  # K/m
A = 2.0  # 1/m

ws = pyarts.Workspace()
ws.disort_settings_agendaSubsurfaceSetup()
ws.freq_grid = [10e9]

z = np.linspace(0, -30, 301)
ws.surf_fieldEarth()
ws.subsurf_field.bottom_depth = min(z)
ws.subsurf_field["scalar absorption"] = A
ws.subsurf_field["scalar ssa"] = 0.0
ws.subsurf_field["t"] = pyarts.arts.GeodeticField3(
    grids=[z[::-1], [0], [0]],
    grid_names=["altitude", "latitude", "longitude"],
    data=(T0 - G * z[::-1]).reshape(len(z), 1, 1),
)
ws.subsurf_field["t"].alt_low = "Linear"
ws.subsurf_field["t"].alt_upp = "Linear"

ws.spectral_rad_transform_operatorSet(option="Tb")
ws.abs_species = []
ws.abs_bands = {}
ws.spectral_propmat_agendaAuto()
ws.spectral_rad_path_agendaSet(option="Emission")
ws.ray_path_observer_agendaSetGeometric()
ws.atm_fieldInit(toa=0.0)

ws.ray_point.pos = [0, 0, 0]
ws.ray_point.los = [0, 0]


def emission():
    ws.spectral_radSubsurfaceDisortEmission(
        fourier_mode_dimension=1,
        legendre_polynomial_dimension=1,
        quadrature_dimension=16,
        depth_profile=z,
    )


# %% Every level of the field, for the upward streams

emission()
ws.disort_spectral_rad_fieldApplyUnit()

# Copies, since the next calculation replaces the field
depth = -np.array(ws.disort_spectral_rad_field.alt_grid)
zen = np.array(ws.disort_spectral_rad_field.zen_grid)
data = np.array(ws.disort_spectral_rad_field.data)
up = zen < 90
mu = np.cos(np.radians(zen[up]))
levels = depth <= 20

assert data.shape[1] == len(depth), "One radiance per level"

tb = data[0, levels][:, 0][:, up]
expected = (T0 + G * depth[levels])[:, None] + G * mu[None, :] / A
assert np.allclose(tb, expected, rtol=0, atol=1e-6), np.abs(tb - expected).max()

# %% The radiance leaving the surface, at a quadrature direction

k = np.flatnonzero(up)[0]
ws.ray_point.los = [zen[k], 0]
emission()
ws.spectral_radApplyForwardUnit()

expected = T0 + G * np.cos(np.radians(zen[k])) / A
assert np.isclose(ws.spectral_rad[0, 0], expected, rtol=0, atol=1e-6), (ws.spectral_rad[0, 0], expected)
