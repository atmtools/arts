"""
Polarized skylight with the vector DISORT solver (VDISORT).

Sunlight at 500 nm is Rayleigh scattered by the air.  VDISORT solves for the
full Stokes vector, so the sky seen from the ground has a degree of linear
polarization.  Notice that it is largest about 90 degrees away from the sun.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

pa.data.download()
ws = pa.Workspace()

# %% Air that only scatters, Rayleigh-like, at 500 nm
ws.freq_grid = [pa.arts.convert.wavelen2freq(500e-9)]
ws.abs_speciesSet(species=[])
ws.spectral_propmat_agendaAuto()
ws.surf_fieldPlanet(option="Earth")
ws.surf_field[pa.arts.SurfaceKey("t")] = 295.0
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.atm_scat_species = [pa.arts.GasScatterer(pa.arts.AirSimpleGasScattering(), pa.arts.RayleighGasScattering(0.0))]
ws.spectral_propmat_scat_spectral_agendaSet(option="FromSpeciesTRO")

# %% A sun to the north, 30 degrees from zenith of the observer at (0, 0)
ws.sunBlackbody(lat=30.0, lon=0.0)

# %% VDISORT with the sun, scattering species and a black surface
ws.vdisort_settings_agendaSetup(
    layer_emission_setting="None", scattering_setting="ScatteringSpecies",
    space_setting="None", sun_setting="Sun", surf_setting="None",
)

# %% The radiance field, in the plane of the sun (propagation azimuth 180 travels away from the sun)
ws.vdisort_spectral_rad_fieldProfile(
    lat=0.0, lon=0.0, max_stepsize=2e3, quadrature_dimension=32,
    legendre_polynomial_dimension=3, fourier_mode_dimension=3, azi_grid=[0.0, 180.0],
)

# %% Degree of linear polarization of the sky seen from the ground
field = ws.vdisort_spectral_rad_field
data = np.asarray(field.data)[0, -1]  # the ground level: [azimuth, zenith, stokes]
down = np.asarray(field.zen_grid) > 90  # radiation travelling down
dolp = np.hypot(data[..., 1], data[..., 2]) / data[..., 0]
view_zenith = 180 - np.asarray(field.zen_grid)[down]
plt.plot(view_zenith, dolp[1, down], "o-", label="Looking towards the sun")
plt.plot(-view_zenith, dolp[0, down], "s-", label="Looking away from the sun")
plt.axvline(30, color="k", ls=":")
plt.xlabel("Viewing zenith angle [deg]")
plt.ylabel("Degree of linear polarization [-]")
plt.legend()
if "ARTS_HEADLESS" not in os.environ:
    plt.show()
