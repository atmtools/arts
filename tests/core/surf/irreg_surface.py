import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

# Surface data on an irregular set of (lat, lon) positions, as from satellite footprints
values = np.array([1.0, 2.0, 30.0, 50.0])
latlons = np.array([[1.0, 1.0], [50.0, 50.0], [1.0, 5.0], [30.0, 1.0]])

data = pa.arts.SurfaceData(
    pa.arts.IrregularSphericalData2(
        data=values, grids=(pa.arts.IrregularSphericalGrid(latlons.tolist()),), data_name="test_data"
    )
)

lat = np.linspace(latlons[:, 0].min() - 1, latlons[:, 0].max() + 1, 201)
lon = np.linspace(latlons[:, 1].min() - 1, latlons[:, 1].max() + 1, 201)
LON, LAT = np.meshgrid(lon, lat)
field = np.array(data(LAT.ravel(), LON.ravel())).reshape(LAT.shape)

# The data is reproduced at its positions, and every value is a weighted mean of the data
assert np.allclose(data(latlons[:, 0], latlons[:, 1]), values, rtol=1e-14, atol=0)
assert values.min() <= field.min() and field.max() <= values.max()


# Few positions: one is constant; two are linear along their great circle, by symmetry their mean at its midpoint,
# and each end's value beyond it; the field is continuous across the boundary of the triangles
def irregular(positions, data):
    return pa.arts.IrregularSphericalData2(data=data, grids=(pa.arts.IrregularSphericalGrid(positions),))


one = irregular([[10.0, 20.0]], [5.0])
assert all(one.interp(p) == 5.0 for p in ([10.0, 20.0], [-40.0, 100.0], [80.0, -170.0]))

two = irregular([[0.0, 0.0], [0.0, 10.0]], [1.0, 3.0])
assert np.isclose(two.interp([0.0, 5.0]), 2.0, rtol=1e-14)
assert np.isclose(two.interp([4.0, 5.0]), 2.0, rtol=1e-12)
assert two.interp([0.0, -7.0]) == 1.0 and two.interp([0.0, 25.0]) == 3.0

triangle = irregular([[0.0, 0.0], [0.0, 10.0], [10.0, 5.0]], [0.0, 3.0, 6.0])
assert np.isclose(triangle.interp([-1e-9, 5.0]), triangle.interp([1e-9, 5.0]), rtol=1e-9)
assert triangle.interp([10.0, 5.0]) == 6.0

# Positions in columns along meridians, as a regular grid, have their sides on great circles: the field is still
# continuous across them, a step along a walk across a side no larger than the steepest slope of a triangle allows
spacing, step = 0.03, 1e-4
grid = [[lat, lon] for lat in np.arange(9) * spacing for lon in np.arange(3) * spacing]
random = np.random.default_rng(1).uniform(0.0, 1.0, len(grid))
columns = irregular(grid, random)
slope = (random.max() - random.min()) * np.sqrt(2) / spacing
for lat in np.arange(0.5, 8) * spacing:
    for side in (0.0, 2 * spacing):
        walk = [columns.interp([lat, lon]) for lon in np.arange(side - 0.01, side + 0.01, step)]
        assert np.abs(np.diff(walk)).max() <= 1.5 * slope * step

plt.contourf(LON, LAT, field, levels=50)
plt.colorbar(label="test_data")
plt.plot(latlons[:, 1], latlons[:, 0], "ko")
plt.xlabel("Longitude [deg]")
plt.ylabel("Latitude [deg]")

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
