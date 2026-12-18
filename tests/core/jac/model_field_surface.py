"""Surface data of models of another key, retrieved through that key

The surface temperature, and then also the refractive index, are the data of models of a surface property X, which
give their derivatives with respect to the stored values of X in the same call.  The Jacobian of X through the models,
from those derivatives, must be that of perturbing the stored values of X, through which the models give other
temperatures and refractive indices.  X affects the radiance only through the models.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pyarts

ws = pyarts.workspace.Workspace()

ws.freq_grid = np.linspace(20e9, 200e9, 5)

ws.abs_species = []
ws.abs_bands = {}
ws.spectral_propmat_agendaAuto()

ws.surf_fieldPlanet(option="Earth")
ws.atm_fieldRead(toa=120e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)

ws.spectral_rad_transform_operator = "Tb"
ws.ray_path_observer_agendaSetGeometric()
ws.measurement_sensorsSimple(pos=[110e3, 0, 0], los=[160.0, 30.0])

# %% X, the input of the models, around where the line of sight reaches the surface

xkey = pyarts.arts.SurfacePropertyTag("x")
nkey = pyarts.arts.SurfacePropertyTag("scalar refractive index")
xlat = np.array([-2.0, 2.0])
xlon = np.array([-2.0, 2.0])
xval = np.array([[0.5, 0.6], [0.7, 0.4]])


def set_x(values):
    ws.surf_field[xkey] = pyarts.arts.GeodeticField2(
        name="X", data=values, grid_names=["Latitude", "Longitude"], grids=[xlat, xlon]
    )


def model_of(f, df):
    """The model of f(X), with X bilinear in latitude and longitude, and df its derivative by X"""

    def model(lat, lon, field, derivatives):
        x = np.array(field[xkey].data.data).ravel()
        wa = (np.asarray(lat) - xlat[0]) / (xlat[1] - xlat[0])
        wo = (np.asarray(lon) - xlon[0]) / (xlon[1] - xlon[0])

        # The flat index of each corner of the cell, and its weight at the points
        corners = [(0, (1 - wa) * (1 - wo)), (1, (1 - wa) * wo), (2, wa * (1 - wo)), (3, wa * wo)]
        xa = sum(w * x[i] for i, w in corners)

        values = f(xa)
        if not derivatives:
            return values

        # The Jacobian df/dX [point, stored value of X]
        jac = np.zeros((len(xa), x.size))
        for i, w in corners:
            jac[:, i] = df(xa) * w
        return values, {xkey: jac}

    return model


def measurement_jac_perturbed(DX=1e-6):
    """The Jacobian of the measurement by the stored values of X, by perturbing them, and the measurement"""
    ws.jac_targetsInit()
    ws.jac_targetsFinalize()
    ws.measurement_vecFromSensor()
    y = np.array(ws.measurement_vec)

    jac = []
    for i in range(xval.size):
        x = xval.copy().ravel()
        x[i] += DX
        set_x(x.reshape(xval.shape))
        ws.measurement_vecFromSensor()
        jac.append((np.array(ws.measurement_vec) - y) / DX)
    set_x(xval)
    return y, np.array(jac).T


def measurement_jac_analytic(*internal):
    """The Jacobian of the measurement by the stored values of X through the models, and the measurement"""
    ws.jac_targetsInit()
    ws.jac_targetsAddSurface(target=xkey)
    ws.jac_targetsFinalize()

    targets = ws.jac_targets.surf
    assert len(targets) == 1 + len(internal), "One internal target per model"
    assert targets[0].type == xkey and targets[0].x_size == xval.size and not targets[0].internal_only, "X is retrieved"
    for target, key in zip(targets[1:], internal):
        assert target.type == key and target.x_size == 0 and target.internal_only, (
            "The data of a model of the target X is an internal target without a state of its own"
        )

    ws.measurement_vecFromSensor()
    return np.array(ws.measurement_vec), np.array(ws.measurement_jac)


def check(title, internal):
    y_perturbed, jac_perturbed = measurement_jac_perturbed()
    y, jac = measurement_jac_analytic(*internal)
    assert np.allclose(y, y_perturbed), "The models give the same data either way"

    scale = np.abs(jac_perturbed).max()
    print(f"{title}: max |analytic - perturbed| / max |perturbed|:", np.abs(jac - jac_perturbed).max() / scale)

    if "ARTS_HEADLESS" not in os.environ:
        f = np.array(ws.freq_grid) / 1e9
        for i in range(xval.size):
            plt.plot(f, jac[:, i], f"C{i}-", label=f"analytic, X[{i}]")
            plt.plot(f, jac_perturbed[:, i], f"C{i}x", label=f"perturbed, X[{i}]")
        plt.xlabel("Frequency [GHz]")
        plt.ylabel("dTb / dX [K]")
        plt.title(title)
        plt.legend()
        plt.show()

    assert scale > 0, "X affects the measurement through the models"
    assert np.allclose(jac, jac_perturbed, rtol=1e-3, atol=1e-4 * scale), (
        "The Jacobian through the models is that of perturbing X"
    )


set_x(xval)

# %% The temperature of the blackbody surface as the data of a model of X

ws.spectral_rad_surface_agendaSet(option="Blackbody")
ws.surf_field[pyarts.arts.SurfaceKey.t] = pyarts.arts.SurfaceModelField(
    inputs=[xkey], model=model_of(lambda x: 200 + 100 * x**2, lambda x: 200 * x)
)

check("Blackbody", [pyarts.arts.SurfaceKey.t])

# %% Also the refractive index of the reflecting surface, by spectral_radSurfaceReflectance

ws.spectral_rad_surface_agendaSet(option="SurfaceReflectance")
ws.spectral_surf_refl_agendaSet(option="FlatRealFresnel")
ws.surf_field[nkey] = pyarts.arts.SurfaceModelField(
    inputs=[xkey], model=model_of(lambda x: 1.5 + 2 * x, lambda x: 2 + 0 * x)
)

check("Reflectance", [pyarts.arts.SurfaceKey.t, nkey])
