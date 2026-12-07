"""
A thin-lens camera on the Moon takes a 183 GHz picture of the Earth.

Each pixel is one measurement element with its own line of sight.  Notice that
the pixels that miss the Earth see the 2.7 K cosmic background.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

MOON_DISTANCE = 384400e3
FOCAL_LENGTH = 0.05

ws = pa.Workspace()
pa.data.download()

# %% Cheap absorption at one frequency and a tropical atmosphere
ws.freq_grid = [183.31e9]
ws.abs_speciesSet(species=["O2-PWR98", "H2O-PWR98"])
ws.ReadCatalogData()
ws.spectral_propmat_agendaAuto()
ws.surf_fieldPlanet(option="Earth")
ws.surf_field["t"] = 300.0
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.ray_path_observer_agendaSetGeometric()
ws.spectral_rad_transform_operatorSet(option="Tb")

# %% A 24 x 24 pixel camera whose CCD covers 2.4 degrees, focused on the Earth
ccd = 2 * FOCAL_LENGTH * np.tan(np.radians(1.2))
ws.measurement_sensorsInit()
ws.measurement_sensorsAddCamera(pos=[MOON_DISTANCE, 0.0, 0.0], los=[180.0, 0.0], n_h=24, n_w=24,
                                ccd_h=ccd, ccd_w=ccd, focal_length=FOCAL_LENGTH,
                                aperture_diameter=0.025, focus_distance=MOON_DISTANCE)

# %% Take the picture, and give it the camera's rows and columns
ws.measurement_vecFromSensor()
picture = ws.measurement_sensors[0].reshape(ws.measurement_vec)
rows, cols = np.asarray(picture.grids[0]), np.asarray(picture.grids[1])
plt.imshow(np.asarray(picture.data)[:, :, 0], origin="lower", cmap="inferno",
           extent=[cols[0], cols[-1], rows[0], rows[-1]])
plt.colorbar(label="Brightness temperature [K]")
plt.xlabel("Column offset [deg]")
plt.ylabel("Row offset [deg]")

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
