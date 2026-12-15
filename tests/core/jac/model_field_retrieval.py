"""The temperature from a non-local model of another key, retrieved through the input of the model

The model gives the temperature T(z) from a profile X, and the derivatives dT(z)/dX_j in the same call.  T at one
altitude depends on X at many altitudes, through a smoothing kernel, and non-linearly.  X is stored as the volume
mixing ratio of Ar, which neither absorbs nor broadens the O2 line here, so it affects the radiance only through the
model.

1. The Jacobian of spectral_radClearskyEmissionModelDerivatives must be that of perturbing each X_j and running the
   model and spectral_radClearskyEmission again.
2. An OEM retrieval of X with the EmissionModelDerivatives option of spectral_rad_path_agenda must fit a noisy
   spectrum to its noise, and give back the temperature of the true X.

Without ARTS_HEADLESS, the Jacobians and the retrieval are plotted before they are checked.
"""

import os

import numpy as np
import pyarts3 as pyarts

ws = pyarts.workspace.Workspace()

line_f0 = 118750348044.712
ws.freq_grid = np.linspace(-20e6, 20e6, 201) + line_f0

ws.abs_speciesSet(species=["O2-66"])
ws.ReadCatalogData()
ws.abs_bandsSelectFrequencyByLine(fmin=40e9, fmax=120e9)
ws.WignerInit()
ws.spectral_propmat_agendaAuto()

ws.surf_fieldPlanet(option="Earth")
ws.surf_field[pyarts.arts.SurfaceKey("t")] = 295.0
ws.atm_fieldRead(toa=120e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)

ws.spectral_rad_transform_operator = "Tb"
ws.spectral_rad_space_agendaSet(option="UniformCosmicBackground")
ws.spectral_rad_surface_agendaSet(option="Blackbody")
ws.ray_path_observer_agendaSetGeometric()

# %% The model: T(z) = T_ref(z) + A s(z) + B s(z)^2, with s(z) = sum_j G(z - z_j) X_j a smoothing of X

xkey = pyarts.arts.SpeciesEnum.Ar
xalt = np.linspace(0, 120e3, 25)
zref = np.linspace(0, 120e3, 241)
tref = np.array(ws.atm_field["t"](zref, 0 * zref, 0 * zref))  # The AFGL temperature, before the model replaces it
A, B, WIDTH = 40.0, -15.0, 8e3


def kernel(alt):
    """G[k, j] = G(alt_k - z_j), normalized so that a constant X gives s = X"""
    g = np.exp(-0.5 * ((np.asarray(alt)[:, None] - xalt[None, :]) / WIDTH) ** 2)
    return g / g.sum(axis=1, keepdims=True)


def set_x(values):
    ws.atm_field[xkey] = pyarts.arts.GriddedField3(
        name="X",
        data=np.asarray(values).reshape(-1, 1, 1),
        grid_names=["Altitude", "Latitude", "Longitude"],
        grids=[xalt, [0], [0]],
    )


def model(alt, lat, lon, field, derivatives):
    """The temperature at the points, and, if derivatives, dT/dX_j at each point"""
    x = np.array(field[xkey].data.data).ravel()
    g = kernel(alt)
    s = g @ x
    values = np.interp(alt, zref, tref) + A * s + B * s**2
    if not derivatives:
        return values
    dtds = A + 2 * B * s
    return values, [
        [(xkey, j, float(dtds[k] * g[k, j])) for j in np.flatnonzero(g[k] > 1e-12)]
        for k in range(len(alt))
    ]


x_true = 0.3 + 0.25 * np.sin(xalt / 30e3) + 0.15 * np.exp(-0.5 * ((xalt - 60e3) / 10e3) ** 2)
set_x(x_true)
ws.atm_field[pyarts.arts.AtmKey.t] = pyarts.arts.AtmModelField(inputs=[xkey], model=model)
t_true = model(zref, 0 * zref, 0 * zref, ws.atm_field, False)

# %% 1. The Jacobian through the model, against perturbation

ws.measurement_sensors = []
ws.jac_targetsInit()
ws.jac_targetsAddSpeciesVMR(species="Ar")
ws.jac_targetsFinalize()

ws.ray_pathGeometric(pos=[100e3, 0, 0], los=[180.0, 0.0], max_stepsize=1000.0)
ws.spectral_radClearskyEmissionModelDerivatives()
ws.spectral_radApplyUnitFromSpectralRadiance()
rad = np.array(ws.spectral_rad)
jac = np.array(ws.spectral_rad_jac)

ws.jac_targetsInit()
ws.jac_targetsFinalize()
DX = 1e-6
ws.spectral_radClearskyEmission()
ws.spectral_radApplyUnitFromSpectralRadiance()
rad0 = np.array(ws.spectral_rad)
jac_fd = []
for j in range(len(xalt)):
    x = x_true.copy()
    x[j] += DX
    set_x(x)
    ws.spectral_radClearskyEmission()
    ws.spectral_radApplyUnitFromSpectralRadiance()
    jac_fd.append((np.array(ws.spectral_rad) - rad0) / DX)
set_x(x_true)
jac_fd = np.stack(jac_fd, axis=1)  # [f, x], as spectral_rad_jac

rel = np.abs(jac - jac_fd).max() / np.abs(jac_fd).max()
print(f"max |analytic - perturbed| / max |perturbed| = {rel:.2e}")

# %% 2. OEM retrieval of X through the model

ws.measurement_sensors = []
ws.measurement_sensorsAddSimple(freq_grid=ws.freq_grid, pos=[100e3, 0, 0], los=[180.0, 0.0])
ws.spectral_rad_path_agendaSet(option="EmissionModelDerivatives")

NOISE = 0.1
rng = np.random.default_rng(1)
ws.jac_targetsInit()
ws.jac_targetsFinalize()
ws.measurement_vecFromSensor()
y = np.array(ws.measurement_vec) + rng.normal(0, NOISE, len(ws.freq_grid))

x_apriori = np.full_like(x_true, 0.3)
set_x(x_apriori)
t_apriori = model(zref, 0 * zref, 0 * zref, ws.atm_field, False)

ws.oemInit()
ws.oemAddSpeciesVMR(species="Ar", matrix=0.2**2 * np.exp(-np.abs(xalt[:, None] - xalt[None, :]) / 10e3))
ws.jac_targetsFinalize()
ws.oem.uncheck()
ws.oem.model_state_vec = []
ws.model_state_vecFromData()
ws.oemSetApriori()
ws.measurement_vec = y
ws.oemSetMeasurement()
ws.oemMeasurementCovmatConstant(value=NOISE**2)
ws.oemFinalizeDiagonal()
ws.oemCalc(settings="gn")

x_ret = np.array(ws.oem.model_state_vec)
set_x(x_ret)
t_ret = model(zref, 0 * zref, 0 * zref, ws.atm_field, False)
y_fit = np.array(ws.oem.measurement_vec_fit)
rms = np.sqrt(np.mean((y - y_fit) ** 2))
inside = (zref > 10e3) & (zref < 80e3)
dt_ret = np.abs(t_ret - t_true)[inside].max()
dt_apriori = np.abs(t_apriori - t_true)[inside].max()
print(f"Residual rms {rms:.3f} K (noise {NOISE} K)")
print(f"|T - T_true| max between 10 and 80 km: retrieved {dt_ret:.2f} K, a priori {dt_apriori:.2f} K")

# %% Plots, before the checks, so that a failing check can be inspected

if "ARTS_HEADLESS" not in os.environ:
    import matplotlib.pyplot as plt

    df = (np.asarray(ws.freq_grid) - line_f0) / 1e6
    colors = plt.cm.viridis(np.linspace(0, 1, len(xalt)))

    fig, ax = plt.subplots(1, 3, figsize=(15, 5), layout="constrained")
    for j in range(0, len(xalt), 3):
        ax[0].plot(df, jac_fd[:, j, 0], color=colors[j], lw=2, alpha=0.5)
        ax[0].plot(df, jac[:, j, 0], color=colors[j], ls="--", lw=1, label=f"{xalt[j] / 1e3:.0f} km")
    ax[0].set_xlabel("Frequency - line centre [MHz]")
    ax[0].set_ylabel("dTb/dX$_j$, Stokes I [K]")
    ax[0].set_title("Analytic (dashed) and perturbation (thick)")
    ax[0].legend(fontsize="small", ncols=5, loc="upper center", bbox_to_anchor=(0.5, -0.15))
    im = ax[1].pcolormesh(df, xalt / 1e3, (jac - jac_fd)[..., 0].T, shading="auto", cmap="RdBu_r")
    fig.colorbar(im, ax=ax[1], label="analytic - perturbation [K]")
    ax[1].set_xlabel("Frequency - line centre [MHz]")
    ax[1].set_ylabel("Altitude of X$_j$ [km]")
    ax[1].set_title(f"Difference, max {rel:.1e} relative")
    im = ax[2].pcolormesh(df, xalt / 1e3, jac[..., 0].T, shading="auto", cmap="viridis")
    fig.colorbar(im, ax=ax[2], label="dTb/dX$_j$ [K]")
    ax[2].set_xlabel("Frequency - line centre [MHz]")
    ax[2].set_ylabel("Altitude of X$_j$ [km]")
    ax[2].set_title("Analytic Jacobian")
    fig.suptitle("The Jacobian of X through the model")

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.5), layout="constrained")
    ax[0].plot(x_true, xalt / 1e3, "k", label="Truth")
    ax[0].plot(x_apriori, xalt / 1e3, "C0:", label="A priori")
    ax[0].plot(x_ret, xalt / 1e3, "C1--", label="Retrieved")
    ax[0].set_xlabel("X")
    ax[0].set_ylabel("Altitude [km]")
    ax[0].set_title("Model input X")
    ax[0].legend()
    ax[1].plot(t_true, zref / 1e3, "k", label="Truth")
    ax[1].plot(t_apriori, zref / 1e3, "C0:", label="A priori")
    ax[1].plot(t_ret, zref / 1e3, "C1--", label="Retrieved")
    ax[1].set_xlabel("Temperature from the model [K]")
    ax[1].set_title("T = model(X)")
    ax[1].legend()
    ax[2].plot(df, y, ".", color="0.6", ms=3, label="Measurement")
    ax[2].plot(df, y_fit, "C1", label="Fit")
    ax[2].set_xlabel("Frequency - line centre [MHz]")
    ax[2].set_ylabel("Tb [K]")
    ax[2].set_title(f"OEM fit, {ws.oem.diagnostics.status}")
    ax[2].legend()
    fig.suptitle("OEM retrieval of X through the model (EmissionModelDerivatives)")

    plt.show()

# %% Checks

assert np.array_equal(rad0, rad), "The same radiance with and without the derivatives"
assert rel < 1e-4, rel

assert not len(ws.oem.diagnostics.errors), str(ws.oem.diagnostics.errors)
assert ws.oem.diagnostics.status == pyarts.arts.OptimalEstimationStatus.Converged, ws.oem.diagnostics
assert rms < 1.2 * NOISE, rms
assert dt_ret < 0.5, dt_ret
