"""
Polarized Planck brightness temperature Jacobians against finite differences.

The Zeeman effect of the 118 GHz oxygen line polarizes the radiation, so all
four Stokes components and their derivatives by the magnetic field are nonzero.
The analytical Jacobian of each component, in brightness temperature, must agree
with central differences of the brightness temperature itself.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pyarts

ws = pyarts.workspace.Workspace()

# %% Zeeman split absorption around the line center

line_f0 = 118750348044.712
ws.freq_grid = line_f0 + np.linspace(-2e6, 2e6, 9)
ws.abs_speciesSet(species=["O2-66"])
ws.ReadCatalogData()
ws.abs_bandsSelectFrequencyByLine(fmin=118e9, fmax=119e9)
ws.abs_bandsSetZeeman(species="O2-66", fmin=118e9, fmax=119e9)
ws.WignerInit()
ws.spectral_propmat_agendaAuto()

# %% Atmosphere with a constant magnetic field

ws.surf_fieldPlanet(option="Earth")
ws.surf_field[pyarts.arts.SurfaceKey("t")] = 295.0
ws.atm_fieldRead(toa=120e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.atm_fieldIGRF(time="2000-03-11 14:39:37")
for c in "uvw":
    ws.atm_field[f"mag_{c}"] = ws.atm_field[f"mag_{c}"](90e3, 0, 0)

# %% One down-looking channel per Stokes component, in brightness temperature

ws.ray_path_obs_agendaSetGeometric()
ws.spectral_rad_transform_op = "Tb"
ws.measurement_sensorsInit()
for pol in "IQUV":
    ws.measurement_sensorsAddSimple(pos=[110e3, 0, 0], los=[160.0, 0.0], pol=pol)

ws.jac_targetsInit()
for c in "uvw":
    ws.jac_targetsAddMagneticField(component=c)
ws.jac_targetsFinalize()


def stokes_tb():
    """The brightness temperatures as [Stokes component, frequency]"""
    ws.measurement_vecFromSensor()
    return np.array(ws.measurement_vec).reshape(4, -1)


# %% Analytical Jacobian and central differences, as [Stokes component, frequency, magnetic component]

tb = stokes_tb()
jac = np.array(ws.measurement_jac).reshape(4, -1, 3)

d = 1e-9
fd = np.empty_like(jac)
for i, c in enumerate("uvw"):
    mag = ws.atm_field[f"mag_{c}"].data
    ws.atm_field[f"mag_{c}"] = mag + d
    tb_up = stokes_tb()
    ws.atm_field[f"mag_{c}"] = mag - d
    tb_down = stokes_tb()
    ws.atm_field[f"mag_{c}"] = mag
    fd[..., i] = (tb_up - tb_down) / (2 * d)

# %% Plot and compare

if "ARTS_HEADLESS" not in os.environ:
    df = (np.array(ws.freq_grid) - line_f0) / 1e6
    fig, axs = plt.subplots(4, 3, sharex=True, figsize=(12, 10))
    for k, s in enumerate("IQUV"):
        for i, c in enumerate("uvw"):
            axs[k, i].plot(df, jac[k, :, i], label="Analytical")
            axs[k, i].plot(df, fd[k, :, i], "x", label="Finite difference")
            axs[k, i].set_title(f"d{s} / dmag_{c}")
    axs[0, 0].legend()
    for ax in axs[-1]:
        ax.set_xlabel("Frequency offset [MHz]")
    fig.supylabel("Jacobian [K / T]")
    plt.show()

assert np.all(np.abs(tb[1:]).max(axis=1) > 1.0), f"Expected polarized radiation, got Stokes [K]:\n{tb}"

error = np.abs(jac - fd).max(axis=1) / np.abs(fd).max(axis=1)
assert np.all(error < 1e-2), f"Relative error [Stokes component, magnetic component]:\n{error}"
