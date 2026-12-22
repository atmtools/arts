"""IrregularAntennaPattern weights a beam at irregular directions around the boresight

1. from_gain of a gain of one gives the solid angle of the triangles, 4 pi for
   directions all around the sphere, within the error that the grid estimates
   for the number of points, and needs triangles.  On one large triangle, its
   weights are those of sampling the triangle finely with the grid's own
   interpolation weights, which the plane triangle's split of the solid angle
   among the corners misses by 3%.
2. from_polar on the directions of a pattern on rings is that pattern: the
   same lines of sight and weights as GriddedAntennaPattern, rolled or not,
   polarization included.
3. from_rectangular on the directions of a rectangular grid is that grid: the
   same lines of sight and weights as GaussianRectangularAntenna.
4. from_polar of a fine Gaussian on coarser directions keeps the total weight,
   stays centred on the boresight, and has nearly the second moment 2 std^2 of
   the Gaussian; the linear interpolation between the directions widens it.
5. The weights can be given, are normalized to sum to one, and the pattern can
   be the beam of a camera.
6. The pattern, by its gain and by its weights, and its grid can be plotted.
"""

import numpy as np
import pyarts3 as pyarts

sensors = pyarts.arts.sensors
Grid = pyarts.arts.IrregularSphericalGrid

pos = pyarts.arts.Vector3([800e3, 10.0, 20.0])
bore = np.array([130.0, 40.0])
ell = pyarts.arts.planets.Earth.ellipsoid

channel = sensors.DiracChannel(100e9)
channel.polarization.state = [1.0, 1.0, 0.0, 0.0]


def latlon(g, azi, zen):
    """The [lat, lon] [deg] of the direction g bore + azi e_azi + zen e_zen"""
    return np.degrees(np.stack([np.arctan2(zen, np.hypot(g, azi)), np.arctan2(azi, g)], axis=-1))


def polar_latlon(z, a):
    """The [lat, lon] [deg] of zenith offset z and azimuth offset a [deg] of GriddedAntennaPattern"""
    z, a = np.radians(z), np.radians(a)
    return latlon(np.cos(z), -np.sin(z) * np.sin(a), np.sin(z) * np.cos(a))


def unit(lat, lon):
    """The unit vector of [lat, lon] [deg]"""
    lat, lon = np.radians(lat), np.radians(lon)
    return np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], axis=-1)


def same_sensor(got, expected, name, los_atol=1e-9, weights_atol=1e-12):
    los_g = np.asarray(got.geometry)[:, 3:]
    los_e = np.asarray(expected.geometry)[:, 3:]
    assert los_g.shape == los_e.shape, name
    d_los = np.abs(np.remainder(los_g - los_e + 180.0, 360.0) - 180.0).max()
    w_g = np.array([e.dense for e in got.elements])
    w_e = np.array([e.dense for e in expected.elements])
    d_weights = np.abs(w_g - w_e).max()
    print(f"{name}: max |dlos| {d_los:.1e} deg, max |dweights| {d_weights:.1e}")
    assert d_los < los_atol, name
    assert d_weights < weights_atol, name


def centred_moments(pattern):
    """The centre [lat, lon] [deg] and the mean squared angle from the boresight [deg^2] of a pattern's weights"""
    sensor = pattern(sensors.DiracChannel(100e9), pos, [180.0, 0.0], ell)
    w = np.array(sensor.elements[0].dense)[:, 0, 0]
    enu = np.array([pyarts.arts.geodetic.los2enu(l) for l in np.asarray(sensor.geometry)[:, 3:]])
    # At nadir with azimuth 0 the boresight is down, e_zen south and e_azi east
    centre = (w @ enu) / np.sum(w)
    angle = np.degrees(np.arccos(np.clip(-enu[:, 2], -1, 1)))
    return latlon(-centre[2], centre[0], -centre[1]), np.sum(w * angle**2) / np.sum(w)


# 1. A gain of one over the sphere gives 4 pi, within the estimated error
n = 200
i = np.arange(n) + 0.5
sphere = Grid(np.stack([np.degrees(np.arcsin(1 - 2 * i / n)),
                        np.degrees(np.remainder(np.pi * (1 + 5**0.5) * i, 2 * np.pi)) - 180.0], axis=-1).tolist())
for points in [2, 3, 4, 6]:
    total = np.sum(sensors.IrregularAntennaPattern.from_gain(sphere, np.ones(n), points).weights)
    error = sphere.triangle_weight_integrals_error(points)
    print(f"sphere, {points} points: sum / 4 pi - 1 = {total / (4 * np.pi) - 1:.1e}, estimated error {error:.1e}")
    assert abs(total / (4 * np.pi) - 1) <= error, (points, total / (4 * np.pi) - 1, error)

full = sensors.IrregularAntennaPattern.from_gain(sphere, np.ones(n), 8)
assert np.isclose(np.sum(full.weights), 4 * np.pi, rtol=1e-12, atol=0), np.sum(full.weights) / (4 * np.pi) - 1

# On one triangle with 40 degree sides, the weights sampled at 0.2 degree cells inside it with the grid's interpolation
corners = np.array([[0.0, 0.0], [40.0, 0.0], [0.0, 40.0]])
triangle = Grid(corners.tolist())
gain = np.array([1.0, 0.5, 0.1])
step = 0.2
cell_lat, cell_lon = np.meshgrid(np.arange(step / 2, 40, step), np.arange(step / 2, 40, step), indexing="ij")
hypotenuse = np.cross(*unit(*corners[1:].T))
inside = np.sign(unit(cell_lat, cell_lon) @ hypotenuse) == np.sign(unit(*corners[0]) @ hypotenuse)
sampled = np.zeros(3)
for la, lo in zip(cell_lat[inside], cell_lon[inside]):
    lag = triangle.weights([la, lo])
    eta = np.zeros(3)
    eta[[int(k) for k in lag.indx]] = list(lag.data)
    sampled += (eta @ gain) * eta * np.cos(np.radians(la)) * np.radians(step) ** 2
weights = np.array(sensors.IrregularAntennaPattern.from_gain(triangle, gain, 12).weights)
print(f"40 degree triangle: weights / sampled - 1 = {weights / sampled - 1}")
assert np.allclose(weights, sampled, rtol=1e-3, atol=0), weights / sampled - 1

try:
    sensors.IrregularAntennaPattern.from_gain(Grid([[0.0, 0.0], [0.5, 0.0]]), [1.0, 1.0], 4)
    raise AssertionError("from_gain must need triangles")
except RuntimeError:
    pass

# 2. On its own directions, a pattern on rings is GriddedAntennaPattern
zen = [0.0, 0.5, 1.0]
azi = [0.0, 90.0, 180.0, 270.0]
gain = np.array([[1.0, 1.0, 1.0, 1.0], [0.9, 0.7, 0.4, 0.6], [0.5, 0.3, 0.1, 0.05]])  # not symmetric
field = sensors.AntennaPatternField(
    data=pyarts.arts.Matrix(gain),
    grids=(pyarts.arts.ZenGrid(zen), pyarts.arts.AziGrid(azi)),
    grid_names=["zen", "azi"],
)
z, a = np.meshgrid(zen[1:], azi, indexing="ij")
rings = np.concatenate([[[0.0, 0.0]], polar_latlon(z.ravel(), a.ravel())])
polar = sensors.IrregularAntennaPattern.from_polar(Grid(rings.tolist()), field)
for roll in [0.0, 25.0]:
    # GriddedAntennaPattern turns its samples in ECEF, and the round trip of the position through it moves the local
    # frame by the precision of ecef2geodetic, 1.4e-9 deg in latitude here, which also turns U by about 1e-11
    same_sensor(polar(channel, pos, bore, ell, roll=roll),
                sensors.GriddedAntennaPattern(field)(channel, pos, bore, ell, roll=roll),
                f"polar, roll {roll}",
                los_atol=1e-8,
                weights_atol=1e-10)

# 3. On its own directions, a Gaussian on a rectangular grid is GaussianRectangularAntenna
STD = 0.4
zen_offsets = [-0.6, -0.2, 0.3, 0.7]
azi_offsets = [-0.5, 0.1, 0.4]
tz, ta = np.meshgrid(np.tan(np.radians(zen_offsets)), np.tan(np.radians(azi_offsets)), indexing="ij")
offset = np.degrees(np.arccos(1 / np.sqrt(1 + tz**2 + ta**2)))
rectangular = sensors.IrregularAntennaPattern.from_rectangular(
    Grid(latlon(np.ones(tz.size), ta.ravel(), tz.ravel()).tolist()),
    zen_offsets,
    azi_offsets,
    np.exp(-0.5 * (offset / STD) ** 2),
)
for roll in [0.0, 25.0]:
    same_sensor(rectangular(channel, pos, bore, ell, roll=roll),
                sensors.GaussianRectangularAntenna(zen_offsets, azi_offsets, STD)(channel, pos, bore, ell, roll=roll),
                f"rectangular, roll {roll}")

# 4. A fine Gaussian on rings of 72 azimuths, shared among coarser rings of 12 that cover it
STD = 0.3
fine_zen = np.linspace(0.0, 5 * STD, 151)
fine_azi = np.linspace(0.0, 360.0, 73)[:-1]
fine = sensors.AntennaPatternField(
    data=pyarts.arts.Matrix(np.repeat(np.exp(-0.5 * (fine_zen / STD) ** 2)[:, None], fine_azi.size, axis=1)),
    grids=(pyarts.arts.ZenGrid(fine_zen), pyarts.arts.AziGrid(fine_azi)),
    grid_names=["zen", "azi"],
)

coarse_zen = [0.15, 0.3, 0.45, 0.6, 0.9, 1.2, 1.6]
coarse_azi = np.linspace(0.0, 360.0, 13)[:-1]
z, a = np.meshgrid(coarse_zen, coarse_azi, indexing="ij")
coarse = sensors.IrregularAntennaPattern.from_polar(
    Grid(np.concatenate([[[0.0, 0.0]], polar_latlon(z.ravel(), a.ravel())]).tolist()), fine)
assert len(coarse.weights) == 1 + z.size

# The cells of the fine rings: caps and annuli between midpoints, the outermost half a step beyond
edges = np.concatenate([[0.0], 0.5 * (fine_zen[1:] + fine_zen[:-1]), [fine_zen[-1] + 0.5 * (fine_zen[-1] - fine_zen[-2])]])
total = np.sum(2 * np.pi * -np.diff(np.cos(np.radians(edges))) * np.exp(-0.5 * (fine_zen / STD) ** 2))
assert np.isclose(np.sum(coarse.weights), total, rtol=1e-12, atol=0), np.sum(coarse.weights) / total - 1

centre, second_moment = centred_moments(coarse)
print(f"coarse: centre {centre} deg, second moment / 2 std^2 - 1 = {second_moment / (2 * STD**2) - 1:.2e}")
assert np.all(np.abs(centre) < 1e-9), centre
# Linear between the directions, the squared angle is too large by about h^2 / 6 across rings h apart and by up to
# (1 - cos^2 15 deg) r^2 along the rings of 12 azimuths, together some 7% of 2 std^2 for these rings
assert 0 < second_moment / (2 * STD**2) - 1 < 0.1, second_moment / (2 * STD**2) - 1

# 5. Given weights are normalized to sum to one, and the pattern can be a camera's beam
given = sensors.IrregularAntennaPattern(Grid([[0.0, 0.0], [0.2, 0.0], [0.0, 0.2]]), [1.0, 2.0, 1.0])
assert np.allclose(np.array(given(channel, pos, bore, ell).elements[0].dense)[:, 0, 0], [0.25, 0.5, 0.25],
                   rtol=1e-14, atol=0)

camera = sensors.CameraAntenna(sensors.PixelGrid(rows=[-0.5, 0.5], cols=[0.0]), given)
assert len(camera(channel, pos, bore, ell).elements) == 2

# 6. Plots
pyarts.plots.plot(coarse)
pyarts.plots.plot(coarse, values="weights")
pyarts.plots.plot(coarse.grid)
