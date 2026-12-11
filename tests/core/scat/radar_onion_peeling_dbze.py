"""
Onion peeling of dBZe observations, starting from a state without echo.

Synthetic dBZe observations of a cloud below 7 km are retrieved from a first
guess of no cloud.  dBZe is clipped at dbze_min where there is no echo, as in the
gates above the cloud, so the peeling works in linear Ze: it must recover the
cloud, and keep the first guess where the observations only tell that there is
no echo.

Each gate with echo is peeled onto the level it is centred on, which has most
of its weight, and is fitted to the relative tolerance tau in Ze.  With J the
sensitivities d(ln Ze)/dx of these gates to their levels, the states are then
within ||J^-1|| sqrt(n) tau of the truth for n gates, and the fitted dBZe within
10 / ln(10) tau of the observations.
"""

import numpy as np
import pyarts3 as pyarts

A = pyarts.arts
ws = pyarts.Workspace()

altitude = np.arange(0.0, 12.001e3, 1e3)
grids = [altitude, [0.0], [0.0]]
names = ["altitude", "latitude", "longitude"]


def field(profile):
    return A.GeodeticField3(data=np.asarray(profile)[:, None, None], grids=grids, grid_names=names)


def spectral(profile):
    return A.SpectralGeodeticField4(
        data=np.asarray(profile)[None, :, None, None], grids=[[35e9], *grids], grid_names=["frequency", *names]
    )


ws.atm_field.top_of_atmosphere = altitude[-1]
ws.atm_field["t"] = field(260.0 + 20.0 * (1.0 - altitude / altitude[-1]))
ws.atm_field["p"] = field(1e5 * np.exp(-altitude / 7e3))
ws.surf_fieldPlanet(option="Earth")
ws.surf_field[A.SurfaceKey("h")] = 0.0
ws.surf_field[A.SurfaceKey("t")] = 280.0
ws.abs_speciesSet(species=[])
ws.abs_bands = {}
ws.spectral_propmat_agendaAuto()
ws.max_stepsize = 100.0
ws.ray_path_observer_agendaSetGeometric(max_step_option="step", add_crossings=1, remove_non_atm=1)

extinction = "cloud extinction"
truth = np.where(altitude <= 6e3, 2.5e-5 + 1.2e-5 * np.sin(np.pi * altitude / 6e3) ** 2, 0.0)
truth[0] = 0.0
ws.atm_spectral_field[extinction] = spectral(truth)
ws.atm_spectral_field["cloud ssa"] = spectral(np.full(altitude.size, 0.82))
ws.atm_spectral_field["cloud g"] = 0.15
ws.atm_scat_species = [A.HenyeyGreensteinScatterer(extinction, "cloud ssa", "cloud g")]

# A downlooking radar at the top, with a gate centred on every inner level
ws.freq_grid = [35e9]
ws.measurement_sensorsInit()
ws.radar_range_limits = np.empty((0, 2))
ws.measurement_sensorsAddSimpleRadar(
    pos=[12e3, 0.0, 0.0], los=[180.0, 0.0], pol=[0.5, 0.5, 0.0, 0.0], range_bins=np.arange(0.5e3, 11.501e3, 1e3)
)
radar = dict(transmitted_stokes=[1.0, 1.0, 0.0, 0.0], range_mode="Altitude", unit="dBZe", dbze_min=-99.0)

ws.jac_targetsOff()
ws.measurement_vecFromRadarSingleScattering(**radar)
observed = np.array(ws.measurement_vec)
echo = observed > radar["dbze_min"]
assert echo.any() and not echo.all(), "Need gates with and without echo"

ws.atm_spectral_field[extinction] = spectral(np.zeros_like(altitude))
ws.jac_targetsInit()
ws.jac_targetsAddAtmosphereSpectral(target=extinction, d=1e-7)
ws.jac_targetsFinalize()

TAU = 1e-10
ws.model_state_vecFromRadarOnionPeeling(**radar, state_min=0.0, tolerance=TAU)
state = np.array(ws.model_state_vec)
fit = np.array(ws.measurement_vec_fit)
jac = np.array(ws.measurement_jac)

# The gates with echo and the levels they are centred on
gate_altitude = np.arange(1e3, 11.001e3, 1e3)
levels = np.searchsorted(altitude, gate_altitude[echo])

J = jac[np.ix_(echo, levels)] * np.log(10.0) / 10.0
bound = np.linalg.norm(np.linalg.inv(J), 2) * np.sqrt(echo.sum()) * TAU

np.testing.assert_allclose(state[levels], truth[levels], rtol=0, atol=bound)
np.testing.assert_array_equal(np.delete(state, levels), 0.0)
np.testing.assert_allclose(fit[echo], observed[echo], rtol=0, atol=2 * 10 / np.log(10) * TAU)
