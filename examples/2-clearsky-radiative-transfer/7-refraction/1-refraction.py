"""
Refraction bends a limb ray path towards the surface.

The refractive path is built step by step from the microwave refractive index
of the atmosphere, and is compared with the straight geometric path of the same
line of sight.  Notice that the refracted ray reaches a lower tangent altitude.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

pa.data.download()
ws = pa.Workspace()

# %% Atmosphere and surface
ws.surf_fieldPlanet(option="Earth")
ws.surf_field["t"] = 295.0
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)

# %% A limb view from 600 km, with a geometric tangent altitude of 5 km
pos = [600e3, 0.0, 0.0]
los = [180.0 - pa.arts.geodetic.geometric_tangent_zenith(pos, ws.surf_field.ellipsoid, 5e3), 0.0]
ws.max_stepsize = 1000.0

# %% Geometric path
ws.ray_pathGeometric(pos=pos, los=los)
geometric = pa.arts.ArrayOfPropagationPathPoint(ws.ray_path)

# %% Refractive path: refractive index from the Earth microwave model, no absorption
ws.single_propmat_agendaSetGasMicrowavesEarth()
ws.ray_point_back_propagation_agendaSet(option="RefractiveStepwise")
ws.obs_pos = pos
ws.obs_los = los
ws.freq_grid = [10e9]
ws.spectral_radClearskyEmissionFrequencyDependentPropagation()
refractive = ws.spectral_ray_path[0]

# %% Plot altitude along the paths
for path, name in [(geometric, "Geometric"), (refractive, "Refractive")]:
    alt = np.array([p.pos[0] for p in path])
    lat = np.array([p.pos[1] for p in path])
    plt.plot(lat, alt / 1e3, label=f"{name}, tangent at {alt.min() / 1e3:.2f} km")
plt.ylim(0, 30)
plt.xlabel("Latitude [deg]")
plt.ylabel("Altitude [km]")
plt.legend()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
