"""
measurement_ray_pathsGeometric finds the first crossing of each path with the surface through a pyramid of boxes
around the cells of the elevation, made once for all paths.  The per-ray safe search of ray_path_observer_agenda steps
along every path by the search accuracy, so it finds the first crossing to within that accuracy too.  Both must give
paths that end on the surface at the same places, to within the accuracy, on rough terrain, over a pole where the
longitude grid goes around, where paths leave the grid, where the elevation is extrapolated, and from an observer near
the ground looking just below the horizon at flat ground at the lowest elevation, which the paths reach where the search
for the crossing ends.
"""

import numpy as np
import pyarts3 as pyarts

A = pyarts.arts
ACCURACY = 0.1
rng = np.random.default_rng(3)


def ends(ws):
    """The type of the end of each path and its position in ECEF, copied from measurement_ray_paths"""
    ell = ws.surf_field.ellipsoid
    out = []
    for sensor in ws.measurement_ray_paths:
        for path in sensor:
            end = path[len(path) - 1]
            out.append((str(end.los_type), np.asarray(A.geodetic.geodetic2ecef(np.array(end.pos), ell))))
    return out


def compare(lat, lon, h, pos, los, cyclic=False):
    ws = pyarts.Workspace()
    ws.surf_fieldPlanet(option="Moon")
    ws.surf_field[A.SurfaceKey("h")] = A.GeodeticField2(data=h, grid_names=["lat", "lon"], grids=[lat, lon])
    ws.surf_field[A.SurfaceKey("h")].set_extrapolation("Nearest")
    if cyclic:
        ws.surf_field[A.SurfaceKey("h")].lon_low = ws.surf_field[A.SurfaceKey("h")].lon_upp = "Linear"
    ws.atm_fieldInit(toa=float(h.max()) + 100.0)
    ws.max_stepsize = 1e3
    ws.ray_path_observer_agendaSetGeometric(surf_search_accuracy=ACCURACY, surf_safe_search=1)
    ws.measurement_sensorsInit()
    for p, l in zip(pos, los):
        ws.measurement_sensorsAddSimple(freq_grid=[1e9], pos=p, los=l)

    ws.measurement_ray_pathsFromSensor()
    stepped = ends(ws)
    ws.measurement_ray_pathsGeometric(surf_search_accuracy=ACCURACY)
    prepared = ends(ws)

    for (kind_s, x_s), (kind_p, x_p) in zip(stepped, prepared, strict=True):
        assert kind_s == kind_p == "surface", (kind_s, kind_p)
        # Each finds the crossing to within the accuracy along the path, which moves the end as much at most
        assert np.linalg.norm(x_s - x_p) <= 2 * ACCURACY, np.linalg.norm(x_s - x_p)


n = 200

# Rough terrain, 4 km of relief on cells of about 300 m; half the observers look at the grid from outside it
lat = np.linspace(-1.0, 1.0, 201)
lon = np.linspace(-1.0, 1.0, 201)
LA, LO = np.meshgrid(np.radians(lat), np.radians(lon), indexing="ij")
h = 2000 * np.sin(900 * LA) * np.cos(700 * LO) + 800 * np.cos(2300 * LA + 1700 * LO) + 300 * rng.standard_normal(LA.shape)
pos = [[100e3, rng.uniform(-0.6, 0.6), rng.uniform(-0.6, 0.6) - 1.0 * (k % 2)] for k in range(n)]
los = [[180 - rng.uniform(0, 60), rng.uniform(0, 360)] for _ in range(n)]
compare(lat, lon, h, pos, los)

# The south pole on the grid, the longitude grid around the planet
lat = np.linspace(-90, -88, 81)
lon = np.arange(-180.0, 180.0, 2.0)
LA, LO = np.radians(np.meshgrid(lat, lon, indexing="ij"))
h = 600 * np.sin(400 * np.sin(LA)) * np.cos(300 * np.cos(LA) * np.sin(LO))
h[0] = h[0].mean()
pos = [[100e3, rng.uniform(-89.0, -88.2), rng.uniform(-180, 180)] for _ in range(n)]
los = [[180 - rng.uniform(0, 40), rng.uniform(0, 360)] for _ in range(n)]
compare(lat, lon, h, pos, los, cyclic=True)

# Flat ground at the lowest elevation, with one hill, seen from 60 m below the horizon
lat = np.linspace(-0.5, 0.5, 101)
lon = np.linspace(-0.5, 0.5, 101)
LA, LO = np.meshgrid(lat, lon, indexing="ij")
h = 1500 * np.clip(1 - np.hypot(LA - 0.2, LO + 0.3) / 0.15, 0, None)
pos = [[60.0, 0.0, 0.0] for _ in range(n)]
los = [[90 + rng.uniform(0.6, 3.0), rng.uniform(0, 360)] for _ in range(n)]  # The horizon is 0.47 deg down
compare(lat, lon, h, pos, los)
