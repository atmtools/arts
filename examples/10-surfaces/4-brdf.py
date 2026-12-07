"""
Sunlight reflected by a non-Lambertian surface, computed with DISORT.

A BRDF method replaces the surface of the DISORT settings after the settings
agenda has run.  Notice the sun glint of the Cox-Munk ocean at the sun's zenith
angle in the forward direction, and the backward-peaked Ross-Li land surface.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

ws = pa.Workspace()
pa.data.download()

# %% A Rayleigh-scattering atmosphere at 865 nm with the sun at 30 degrees zenith angle
ws.freq_grid = [pa.arts.convert.wavelen2freq(865e-9)]
ws.abs_speciesSet(species=[])
ws.spectral_propmat_agendaAuto()
ws.atm_scat_species = [pa.arts.GasScatterer.air_simple_rayleigh()]
ws.spectral_propmat_scat_spectral_agendaSet(option="FromSpeciesTRO")
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.surf_fieldPlanet(option="Earth")
ws.surf_field["t"] = 290.0
ws.sunBlackbody(lat=30.0, lon=0.0)

# %% DISORT settings without a surface; the BRDF is added below
ws.ray_pathGeometricDownlooking(lat=0.0, lon=0.0, max_stepsize=5e3)
ws.quadrature_dimension = 32
ws.legendre_polynomial_dimension = 32
ws.fourier_mode_dimension = 32  # The BRDFs need many azimuthal modes
ws.disort_settings_agendaSetup(sun_setting="Sun", surf_setting="None", scattering_setting="ScatteringSpecies")

# %% Solve for each surface; plot the top-of-atmosphere upwelling radiance in the sun's plane
surfaces = {"Cox-Munk ocean, 5 m/s": lambda: ws.disort_settingsSurfaceCoxMunk(wind_speed=5.0),
            "Ross-Li land": ws.disort_settingsSurfaceRossLi}
for label, set_surface in surfaces.items():
    ws.disort_settings_agendaExecute()
    set_surface()
    ws.disort_spectral_rad_fieldCalc(azi_grid=[0.0, 180.0])
    za = np.asarray(ws.disort_spectral_rad_field.zen_grid)
    up = za < 90
    rad = np.asarray(ws.disort_spectral_rad_field.data)[0, 0]  # TOA, (azimuth, zenith)
    plt.plot(np.r_[-za[up][::-1], za[up]], np.r_[rad[1, up][::-1], rad[0, up]], "o-", label=label)

plt.xlabel("Viewing zenith angle [deg] (positive: glint side, away from the sun)")
plt.ylabel("Spectral radiance [W sr$^{-1}$ m$^{-2}$ Hz$^{-1}$]")
plt.legend()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
