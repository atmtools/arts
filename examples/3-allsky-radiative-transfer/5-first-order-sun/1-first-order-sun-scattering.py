"""
Sunlight scattered once by air and by an aerosol layer, seen from the ground.

Air scatters as Rayleigh gas, and a hazy boundary layer as a forward-scattering
Henyey-Greenstein species.  Each line of sight through the sky collects the
sunlight scattered once into it.  Notice the bright aureole that the aerosol
adds around the sun, which is 30 degrees from zenith towards the north.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import pyarts3 as pa

pa.data.download()
ws = pa.Workspace()

# %% Air that only scatters, at 500 nm
ws.freq_grid = [pa.arts.convert.wavelen2freq(500e-9)]
ws.abs_speciesSet(species=[])
ws.spectral_propmat_agendaAuto()
ws.surf_fieldPlanet(option="Earth")
ws.surf_field[pa.arts.SurfaceKey("t")] = 295.0
ws.atm_fieldRead(toa=100e3, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)

# %% A haze layer below 2 km: extinction [1/m], single-scattering albedo and asymmetry
z = np.asarray(ws.atm_field["t"].data.grids[0])
ws.atm_spectral_field["haze ext"] = pa.arts.SpectralGeodeticField4(
    data=np.where(z < 2e3, 1e-4, 0.0)[None, :, None, None],
    grid_names=["frequency", "altitude", "latitude", "longitude"],
    grids=[ws.freq_grid, *ws.atm_field["t"].data.grids],
)
ws.atm_spectral_field["haze ssa"] = 0.95
ws.atm_spectral_field["haze g"] = 0.7

# %% The sun, and scattering of the species as totally randomly oriented particles
ws.sunBlackbody(lat=30.0, lon=0.0)
ws.suns = [ws.sun]
ws.spectral_rad_space_agendaSet(option="SunOrCosmicBackground")
ws.spectral_rad_surface_agendaSet(option="Blackbody")
ws.ray_path_observer_agendaSetGeometric()
ws.spectral_propmat_scat_spectral_agendaSet(option="FromSpeciesTRO")
ws.legendre_degree = 32

# %% Sky radiance in the plane of the sun, positive zenith angles look north
rayleigh = pa.arts.GasScatterer(pa.arts.AirSimpleGasScattering(), pa.arts.RayleighGasScattering(0.0))
haze = pa.arts.HenyeyGreensteinScatterer("haze ext", "haze ssa", "haze g")
zenith = np.linspace(-80, 80, 21) + 1.0  # avoid looking straight into the sun
sky = {}
for name, species in {"Air": [rayleigh], "Air and haze": [rayleigh, haze]}.items():
    ws.atm_scat_species = species
    sky[name] = []
    for za in zenith:
        ws.ray_pathGeometric(pos=[1.0, 0, 0], los=[abs(za), 0 if za > 0 else 180], max_stepsize=1e3)
        ws.ray_path_suns_pathFromPathObserver(just_hit=1)
        ws.spectral_radClearskyScattering()
        sky[name].append(ws.spectral_rad[0][0])

# %% Plot
for name, radiance in sky.items():
    plt.semilogy(zenith, radiance, label=name)
plt.axvline(30, color="k", ls=":")
plt.xlabel("Viewing zenith angle, positive towards the sun [deg]")
plt.ylabel("Spectral radiance [W sr$^{-1}$ m$^{-2}$ Hz$^{-1}$]")
plt.legend()
if "ARTS_HEADLESS" not in os.environ:
    plt.show()
