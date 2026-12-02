import numpy as np
import pyarts3 as pa
import matplotlib.pyplot as plt
import os

values = [1.0, 2.0, 30.0, 50]
latlons = [[1, 1], [50, 50], [1, 5], [30, 1]]

irrgrid = pa.arts.IrregularSphericalGrid(latlons)

data = pa.arts.IrregularGeodeticData2(
    data=pa.arts.Vector(values),
    grids=(irrgrid,),
    data_name="test_data"
)

grid = np.linspace(np.array(latlons).min() - 1, np.array(latlons).max() + 1, 601)
X, Y = np.meshgrid(grid, grid)
at = np.array([X.ravel(), Y.ravel()]).T

data_interp = np.array([data.interp(i) for i in at]).reshape(X.shape)

plt.contourf(X, Y, data_interp, levels=50)
plt.colorbar()
for p in latlons:
    plt.plot(p[0], p[1], 'ko')

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
