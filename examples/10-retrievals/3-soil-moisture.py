"""
A synthetic retrieval of soil moisture through a model of the soil's refractive index.

A radiometer on a tower measures the soil at 1.4 GHz, in vertical and horizontal
polarization, 40 degrees from nadir.  The soil reflects like a flat Fresnel
surface whose refractive index is given by a model of the soil moisture.  The
model also gives the derivative of the refractive index by the soil moisture, so
the soil moisture itself is what the retrieval updates.
Notice that the horizontal polarization is colder than the vertical one, as the
soil reflects more of the cold sky in that polarization.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

ws = pa.Workspace()
pa.data.download()

moisture = pa.arts.SurfacePropertyTag("soil moisture")
refractive_index = pa.arts.SurfacePropertyTag("scalar refractive index")


# %% The model: soil permittivity from the volumetric moisture (Topp et al., 1980)
def permittivity(m):
    return 3.03 + 9.3 * m + 146.0 * m**2 - 76.7 * m**3


def soil(lat, lon, field, derivatives):
    """The refractive index of the soil at the points, and its derivative by the soil moisture"""
    m = np.full(len(lat), field[moisture].data)
    n = np.sqrt(permittivity(m))
    if not derivatives:
        return n
    dn_dm = (9.3 + 292.0 * m - 230.1 * m**2) / (2.0 * n)
    return n, {moisture: dn_dm[:, None]}


# %% Atmosphere, a reflecting soil surface, and a tower radiometer in V and H
ws.freq_grid = [1.4e9]
ws.abs_speciesSet(species=["O2-PWR98", "H2O-PWR98"])
ws.ReadCatalogData()
ws.spectral_propmat_agendaAuto()
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/midlatitude-summer/", missing_is_zero=1)
ws.surf_fieldPlanet(option="Earth")
ws.surf_field[pa.arts.SurfaceKey("t")] = 295.0
ws.surf_field[refractive_index] = pa.arts.SurfaceModelField(inputs=[moisture], model=soil)
ws.spectral_rad_surf_agendaSet(option="SurfaceReflectance")
ws.spectral_surf_refl_agendaSet(option="FlatRealFresnel")
ws.ray_path_obs_agendaSetGeometric()
ws.spectral_rad_transform_op = "Tb"
ws.measurement_sensorsSimple(pos=[15.0, 0, 0], los=[140, 0], pol="Iv")
ws.measurement_sensorsAddSimple(pos=[15.0, 0, 0], los=[140, 0], pol="Ih")

# %% The brightness temperatures over the range of soil moisture
moistures = np.linspace(0.02, 0.45, 44)
tb = []
for m in moistures:
    ws.surf_field[moisture] = m
    ws.measurement_vecFromSensor()
    tb.append(np.array(ws.measurement_vec))
tb = np.array(tb)

# %% The synthetic measurement: soil moisture 0.25 plus 1 K noise
truth = 0.25
noise = 1.0
ws.surf_field[moisture] = truth
ws.measurement_vecFromSensor()
ws.measurement_vec += np.random.default_rng(1).normal(0, noise, 2)
y = np.array(ws.measurement_vec)

# %% Retrieve the soil moisture from an a priori of 0.1, with a 0.1 standard deviation
ws.surf_field[moisture] = 0.1
ws.oemInit()
ws.oemAddSurface(target=moisture, matrix=[[0.1**2]])
ws.jac_targetsFinalize()
ws.model_state_vecFromData()
ws.oemSetApriori()
ws.oemSetMeasurement()
ws.oemMeasurementCovmatConstant(value=noise**2)
ws.oemFinalizeDiagonal()
ws.oemCalc()

retrieved = ws.oem.model_state_vec[0]
print(f"Retrieved soil moisture: {retrieved:.3f} (truth {truth}, a priori 0.1)")

# %% Plot the brightness temperatures, the measurement and the retrieval
fig, ax = plt.subplots()
ax.plot(moistures, tb[:, 0], label="V")
ax.plot(moistures, tb[:, 1], label="H")
ax.plot([truth, truth], y, "ko", label="Measurement")
ax.axvline(retrieved, color="k", ls=":", label="Retrieved")
ax.set(xlabel="Soil moisture [m$^3$/m$^3$]", ylabel="Brightness temperature [K]")
ax.legend()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
