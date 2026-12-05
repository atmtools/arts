# %%
"""
A camera on Enoshima takes a picture of Mt Fuji, about 69 km to the west.

The mountain is a simple concave cone, 3776 m high with a base radius of 22 km,
on a grid of the elevation around it and Enoshima, the rest of the ground at sea
level.  There is no atmosphere to consider.  The ground is a blackbody whose
temperature falls by 6.5 K per km of elevation, so the mountain gets colder
towards its top, and the sky is the cosmic background.

The paths of all pixels are computed at once by measurement_ray_pathsGeometric,
which prepares the elevation for the first crossings of all paths with it, and
the picture is simulated along them by measurement_vecFromRayPaths.  A pixel
that sees the sky sees the cosmic background, and one that sees the ground sees
the blackbody temperature at the elevation where its path ends.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

A = pa.arts
G = A.geodetic

# %% The scene

FUJI = (35.3606, 138.7274)  # [lat, lon] of the summit [deg]
SUMMIT = 3776.0  # [m]
BASE = 22e3  # The radius of the foot of the mountain [m]
ENOSHIMA = [60.0, 35.2995, 139.4800]  # The camera [alt m, lat deg, lon deg]
SEA_LEVEL_T = 288.0  # [K]
LAPSE = 6.5e-3  # [K/m]

lat = np.arange(34.9, 35.8 + 1e-9, 0.005)
lon = np.arange(138.3, 139.6 + 1e-9, 0.005)
LAT, LON = np.meshgrid(lat, lon, indexing="ij")
north = np.radians(LAT - FUJI[0]) * 6371e3
east = np.radians(LON - FUJI[1]) * 6371e3 * np.cos(np.radians(FUJI[0]))
h = SUMMIT * np.clip(1.0 - np.hypot(north, east) / BASE, 0.0, None) ** 1.6

ws = pa.Workspace()
ws.freq_grid = [300e9]
ws.surf_fieldPlanet(option="Earth")
ws.surf_field[A.SurfaceKey("h")] = A.GeodeticField2(data=h, grid_names=["lat", "lon"], grids=[lat, lon])
ws.surf_field[A.SurfaceKey("t")] = A.GeodeticField2(
    data=SEA_LEVEL_T - LAPSE * h, grid_names=["lat", "lon"], grids=[lat, lon]
)
for key in ("h", "t"):
    ws.surf_field[A.SurfaceKey(key)].set_extrapolation("Nearest")

# No atmosphere: nothing absorbs below a top of the atmosphere above the summit
ws.abs_speciesSet(species=[])
ws.abs_bands = {}
ws.spectral_propmat_agendaAuto()
ws.atm_fieldInit(toa=SUMMIT + 1000.0)
ws.max_stepsize = 10e3

ws.spectral_rad_surface_agendaSet(option="Blackbody")
ws.spectral_rad_space_agendaSet(option="UniformCosmicBackground")
ws.spectral_rad_transform_operatorSet(option="Tb")

# %% The camera, looking at the middle of the mountain

ell = ws.surf_field.ellipsoid
camera = G.geodetic2ecef(ENOSHIMA, ell)
target = G.geodetic2ecef([0.45 * SUMMIT, *FUJI], ell)
direction = np.asarray(target) - np.asarray(camera)
los = G.ecef2geodetic_los(camera, direction / np.linalg.norm(direction), ell)[1]

n_h, n_w = 40, 120
focal_length = 0.05
focus_distance = np.linalg.norm(direction)
ccd_h = 2 * focal_length * np.tan(np.radians(4.0))
ccd_w = 2 * focal_length * np.tan(np.radians(16.0))

ws.measurement_sensorsInit()
ws.measurement_sensorsAddCamera(
    pos=ENOSHIMA,
    los=los,
    n_h=n_h,
    n_w=n_w,
    ccd_h=ccd_h,
    ccd_w=ccd_w,
    focal_length=focal_length,
    aperture_diameter=0.025,
    focus_distance=focus_distance,
)

# %% The picture, along the paths of all pixels computed at once

ws.jac_targetsInit()
ws.jac_targetsFinalize()
ws.measurement_ray_pathsGeometric()
ws.measurement_vecFromRayPaths()

sensor = ws.measurement_sensors[0]
image = np.array(sensor.reshape(ws.measurement_vec).data)[:, :, 0]

# The geometry of each pixel, and where its path ends: the ground, or the sky
element = np.array(sensor.reshape(A.Vector(np.arange(len(sensor.elements), dtype=float))).data)[:, :, 0].astype(int)
geometry = [int(np.argmax(np.abs(np.array(sensor.elements[e].dense)).sum(axis=(1, 2)))) for e in element.ravel()]
ends = []
for ig in geometry:
    path = ws.measurement_ray_paths[0][ig]
    end = path[len(path) - 1]
    ends.append((str(end.los_type), float(end.pos[0])))
ground = np.array([kind == "surface" for kind, _ in ends]).reshape(image.shape)
altitude = np.array([alt for _, alt in ends]).reshape(image.shape)

# Where each pixel looks: its elevation above the horizontal, and its azimuth from the line of sight of the camera
poslos = np.asarray(sensor.geometry)[geometry]
elevation = (90.0 - poslos[:, 3]).reshape(image.shape)
azimuth = (np.remainder(poslos[:, 4] - los[1] + 180.0, 360.0) - 180.0).reshape(image.shape)

# %% Checks

assert ground.any() and (~ground).any(), "The picture must show both the ground and the sky"

# The sky is the cosmic background
assert np.allclose(image[~ground], A.constants.cosmic_microwave_background_temperature, rtol=1e-9, atol=0)

# The ground is the blackbody at the temperature of the elevation where the path ends
assert np.allclose(image[ground], SEA_LEVEL_T - LAPSE * altitude[ground], rtol=1e-9, atol=1e-9)

# The summit is in the picture: the highest ground that the picture sees, as seen from the camera, is within a pixel
# of the summit, since the pixels above it look over the summit, and nothing on the ground is colder than the summit
def zenith_from_camera(pos):
    seen = np.asarray(G.geodetic2ecef(pos, ell)) - np.asarray(camera)
    return G.ecef2geodetic_los(camera, seen / np.linalg.norm(seen), ell)[1][0]


ends_pos = []
for ig in geometry:
    path = ws.measurement_ray_paths[0][ig]
    ends_pos.append(np.array(path[len(path) - 1].pos))
ends_pos = np.array(ends_pos).reshape(*image.shape, 3)
pitch = np.abs(np.diff(elevation, axis=0)).max()
highest = min(zenith_from_camera(p) for p in ends_pos[ground])
assert 0.0 <= highest - zenith_from_camera([SUMMIT, *FUJI]) <= 1.5 * pitch, (highest, pitch)
assert image[ground].min() >= SEA_LEVEL_T - LAPSE * SUMMIT - 1e-9

# The ground has no overhangs, so in each column of the picture all the ground is below all the sky
for c in range(n_w):
    if ground[:, c].any() and (~ground[:, c]).any():
        assert elevation[ground[:, c], c].max() < elevation[~ground[:, c], c].min(), f"Column {c} has ground over sky"

# %% The picture

# The colours span the temperatures of the ground; the sky, far colder, is below them
cmap = plt.get_cmap("inferno").copy()
cmap.set_under("midnightblue")
fig, ax = plt.subplots(figsize=(12, 4.5))
im = ax.pcolormesh(
    azimuth, elevation, image, cmap=cmap, shading="nearest", vmin=SEA_LEVEL_T - LAPSE * SUMMIT, vmax=SEA_LEVEL_T
)
ax.set_aspect("equal")
ax.set_xlabel("Azimuth from the line of sight of the camera [deg]")
ax.set_ylabel("Elevation [deg]")
ax.set_title("Mt Fuji from Enoshima at 300 GHz, the ground a blackbody colder towards the top")
plt.colorbar(im, ax=ax, extend="min", label="Brightness temperature [K]")
plt.tight_layout()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
