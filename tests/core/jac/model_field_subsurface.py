"""The subsurface temperature as the data of a model of the density, retrieved through the density

The model gives the temperature a + b rho from the density, interpolated by the field.  The Jacobian of the density
through the model, by perturbing its stored values, must then be b times the Jacobian of a temperature that is stored
as a + b rho on the grid of the density: perturbing a stored density by d changes the temperature as perturbing the
stored temperature by b d does.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pyarts

ws = pyarts.Workspace()

ws.disort_settings_agendaSubsurfaceSetup()

ws.freq_grid = [100e9]

z = np.linspace(0, -30, 401)

ws.surf_fieldEarth()

ws.subsurf_field.bottom_depth = min(z)
ws.subsurf_field["scalar absorption"] = 3
ws.subsurf_field["scalar ssa"] = 0.99

NQUAD = 40

ws.spectral_rad_transform_operator = "Tb"

ws.abs_species = []
ws.abs_bands = {}
ws.spectral_propmat_agendaAuto()
ws.spectral_rad_path_agendaSet(option="Emission")
ws.ray_path_observer_agendaSetGeometric()
ws.atm_fieldInit(toa=0.0)

ws.fourier_mode_dimension = 1
ws.legendre_polynomial_dimension = 1
ws.quadrature_dimension = NQUAD


@pyarts.arts_agenda(ws=ws, fix=False)
def spectral_rad_surface_agenda(ws):
    ws.spectral_radSubsurfaceDisortEmission(depth_profile=z)
    ws.spectral_rad_jacEmpty()


ws.measurement_sensorsSimple(pos=[0, 0, 0], los=[180, 0])

# %% The density, the input of the model, and the temperature that the model gives from it

tkey = pyarts.arts.SubsurfaceKey.t
rkey = pyarts.arts.SubsurfaceKey.rho
zr = np.linspace(0, -30, 21)
rho = np.linspace(1500, 2000, len(zr))
A, B = 100.0, 0.1


def set_data(key, values):
    ws.subsurf_field[key] = pyarts.arts.GeodeticField3(
        grids=[zr[::-1], [0], [0]],
        grid_names=["altitude", "latitude", "longitude"],
        data=values[::-1].reshape(len(zr), 1, 1),
    )
    ws.subsurf_field[key].alt_low = "Linear"
    ws.subsurf_field[key].alt_upp = "Linear"


def model(alt, lat, lon, field, derivatives):
    """T = A + B rho, with rho interpolated by the field"""
    values = A + B * np.array(field[rkey](alt, lat, lon))
    if not derivatives:
        return values

    # The Jacobian dT/drho [point, stored value of rho], from the weights of the interpolation of rho
    jac = np.zeros((len(alt), len(zr)))
    for p in range(len(alt)):
        for i, w in field[rkey].ws(alt[p], lat[p], lon[p]):
            jac[p, i] = B * w
    return values, {rkey: jac}


set_data(rkey, rho)

D = 0.1

# %% The Jacobian of the stored temperature, a + b rho on the grid of the density

set_data(tkey, A + B * rho)

ws.jac_targetsInit()
ws.jac_targetsAddSubsurface(target=tkey)
ws.jac_targetsFinalize()
ws.jac_targetsSetManualSubsurfaceTarget(key=tkey, d=B * D)

ws.measurement_vecFromSensor()
ws.measurement_jacPerturbationFromSensor()

y_t = np.array(ws.measurement_vec)
jac_t = np.array(ws.measurement_jac)

# %% The Jacobian of the density through the model of the temperature

ws.subsurf_field[tkey] = pyarts.arts.SubsurfaceModelField(inputs=[rkey], model=model)

ws.jac_targetsInit()
ws.jac_targetsAddSubsurface(target=rkey)
ws.jac_targetsFinalize()
ws.jac_targetsSetManualSubsurfaceTarget(key=rkey, d=D)

assert [(t.type, t.x_size, t.internal_only) for t in ws.jac_targets.subsurf] == \
    [(rkey, len(zr), False), (tkey, 0, True)], \
    "The temperature of the model of the target rho is an internal target without a state of its own"

ws.measurement_vecFromSensor()
ws.measurement_jacPerturbationFromSensor()

y_rho = np.array(ws.measurement_vec)
jac_rho = np.array(ws.measurement_jac)

print("max |J(rho) - B J(t)| / max |B J(t)|:", np.abs(jac_rho - B * jac_t).max() / np.abs(B * jac_t).max())

if "ARTS_HEADLESS" not in os.environ:
    plt.plot(jac_rho.flatten(), zr[::-1], "x", label="J(rho), through the model")
    plt.plot(B * jac_t.flatten(), zr[::-1], label="B J(t), stored temperature")
    plt.xlabel("dTb / drho [K m^3 / kg]")
    plt.ylabel("Altitude relative to the surface [m]")
    plt.legend()
    plt.show()

assert np.allclose(y_rho, y_t), "The model gives the stored temperature"
assert np.abs(jac_t).max() > 0, "The temperature affects the measurement"
assert np.allclose(jac_rho, B * jac_t, rtol=1e-6, atol=1e-9 * np.abs(B * jac_t).max()), (
    "The Jacobian of the density through the model is that of the temperature times B"
)
