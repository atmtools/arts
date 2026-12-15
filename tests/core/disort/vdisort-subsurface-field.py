"""The radiance leaving a subsurface from a kept field (spectral_radSubsurfaceFromField) against VDISORT per ray

subsurf_spectral_rad_fieldVDisort solves a column of the subsurface below each
node of lat_grid and lon_grid, and keeps the radiance within that propagates
towards the interface along each direction of zen_grid and azi_grid, as a
GriddedSpectralField6, with its derivatives by each model state element in
subsurf_spectral_rad_field_jac.  spectral_radSubsurfaceFromField interpolates it
along the ray refracted at the facet and transmits and reflects as
spectral_radSubsurfaceVDisort does for the column it solves below the ray.  The
subsurface scatters (Henyey-Greenstein) and its temperature varies with depth,
latitude and longitude.

1. At a node, the two give the same radiance but for the interpolation in zenith.
2. Between the nodes, the field interpolates the radiance, and the column below
   the ray interpolates the temperature.  The radiance is linear in the Planck
   source of the temperature, which is nearly linear in it, so the two agree.
3. The derivatives by every element of the temperature field and by the
   refractive index and the loss tangent from the field, its own and those of
   the refraction and the Fresnel coefficients, are the perturbations of
   spectral_radSubsurfaceVDisort by the same steps.
4. Without targets, the field has no derivatives.
5. On a tilted facet, where the refracted ray is turned in the frame of the
   horizontally layered column and its polarization is rotated into the
   facet's basis, the two still agree.
6. A longitude grid that goes around the planet is cyclic: across +-180
   degrees, between its last node and its first, the two agree as in 2.

Without ARTS_HEADLESS, the field is plotted: the radiance within towards the
interface and its polarization against the zenith angle of its direction, and
its derivatives by the temperature at each depth.
"""

import os

import numpy as np
import pyarts3 as pyarts

A = pyarts.arts

FREQ = np.array([280e9, 490e9])
DEPTHS = np.concatenate([[0.0], -np.geomspace(1e-3, 0.5, 12)])
LAT = np.array([-0.02, 0.02])
LON = np.array([-0.02, 0.02])
ZEN = np.linspace(0.0, 66.0, 331)  # The directions within, propagating towards the interface [deg]

ws = pyarts.Workspace()
ws.freq_grid = FREQ
ws.surf_fieldPlanet(option="Moon")
ws.surf_field[A.SurfaceKey("h")] = 0.0
ws.atm_fieldInit(toa=1000.0)
ws.abs_speciesSet(species=[])
ws.abs_bands = {}
ws.spectral_propmat_agendaAuto()
ws.ray_path_observer_agendaSetGeometric()
ws.spectral_rad_path_agendaSet(option="Emission")
ws.spectral_rad_space_agendaSet(option="UniformCosmicBackground")
ws.spectral_rad_surface_agendaSet(option="Blackbody")

# The temperature on depths reaching below the column, at the corners of a small square
depth = np.sort(np.append(DEPTHS, -0.6))
ws.subsurf_field.bottom_depth = float(depth[0])
D, LA, LO = np.meshgrid(depth, LAT, LON, indexing="ij")
temperature = 230.0 + 90.0 * np.exp(D / 0.04) + 400.0 * LA + 300.0 * LO
ws.subsurf_field[A.SubsurfaceKey("t")] = A.GeodeticField3(
    data=temperature, grid_names=["alt", "lat", "lon"], grids=[depth, LAT, LON]
)


def spectral(values):
    return A.SpectralGeodeticField4(
        data=np.reshape(values, (-1, 1, 1, 1)), grid_names=["frequency", "alt", "lat", "lon"], grids=[FREQ, [0.0], [0.0], [0.0]]
    )


ws.subsurf_spectral_field["refractive index"] = spectral([1.7, 1.75])
ws.subsurf_spectral_field["loss tangent"] = spectral([0.008, 0.01])
ws.subsurf_spectral_field["scattering extinction"] = spectral([20.0, 40.0])
ws.subsurf_spectral_field["single scattering albedo"] = spectral([0.8, 0.7])
ws.subsurf_spectral_field["asymmetry parameter"] = spectral([0.3, 0.4])
ws.subsurf_scat_species = [
    A.HenyeyGreensteinScatterer("scattering extinction", "single scattering albedo", "asymmetry parameter")
]

ws.quadrature_dimension = 8
ws.legendre_polynomial_dimension = 8
ws.fourier_mode_dimension = 1
ws.subsurf_vdisort_settings_agendaSetup(scattering_setting="ScatteringSpecies")
ws.lat_grid = LAT
ws.lon_grid = LON
ws.zen_grid = ZEN
ws.measurement_sensors = []


def ray(lat, lon, los=(40.0, 30.0), alt=0.0):
    point = A.PropagationPathPoint()
    point.pos = [alt, lat, lon]
    point.los = list(los)
    point.pos_type = point.los_type = A.PathPositionType("surface")
    ws.ray_point = point


def per_ray():
    ws.spectral_radSubsurfaceVDisort(depth_profile=DEPTHS)
    return np.asarray(ws.spectral_rad).copy()


def from_field():
    ws.spectral_radSubsurfaceFromField()
    return np.asarray(ws.spectral_rad).copy(), np.asarray(ws.spectral_rad_jac).copy()


def targets(d_t, d_n, d_tan):
    ws.jac_targetsInit()
    ws.jac_targetsAddSubsurface(target="t", d=d_t)
    ws.jac_targetsAddSubsurfaceSpectral(target="refractive index", d=d_n)
    ws.jac_targetsAddSubsurfaceSpectral(target="loss tangent", d=d_tan)
    ws.jac_targetsFinalize()


# %% 1. At a node, the same radiance but for the interpolation in zenith
ws.jac_targetsInit()
ws.jac_targetsFinalize()
ws.subsurf_spectral_rad_fieldVDisort(depth_profile=DEPTHS)
assert len(ws.subsurf_spectral_rad_field_jac) == 0, "4. no targets, no derivatives"
ray(LAT[0], LON[1])
expected = per_ray()
got, _ = from_field()
assert np.allclose(got, expected, rtol=1e-7, atol=1e-30), (got, expected)
assert abs(got[0, 1]) > 1e-3 * got[0, 0], "the ray must be polarized for the test to mean anything"

# %% 2. Between the nodes, interpolating the radiance and interpolating the temperature agree
ray(0.0, 0.005)
expected = per_ray()
got, _ = from_field()
assert np.allclose(got, expected, rtol=5e-6, atol=1e-30), (got, expected)

# %% 3. The derivatives are the perturbations of the per-ray method by the same steps
D_T, D_N, D_TAN = 0.1, 1e-4, 1e-6
targets(D_T, D_N, D_TAN)
ws.subsurf_spectral_rad_fieldVDisort(depth_profile=DEPTHS)
# Copies, as the workspace variables are computed again below
field = A.GriddedSpectralField6(ws.subsurf_spectral_rad_field)
field_jac = A.ArrayOfGriddedSpectralField6(ws.subsurf_spectral_rad_field_jac)
assert len(field_jac) == ws.jac_targets.x_size() == temperature.size + 2 * len(FREQ)
ray(0.0, 0.005)
y, jac = from_field()
ws.jac_targetsInit()
ws.jac_targetsFinalize()
y0 = per_ray()

# The elements of the model state are the field data in order; the views alias it
reference = np.zeros_like(jac)
flat = np.asarray(ws.subsurf_field[A.SubsurfaceKey("t")].data.data).reshape(-1)
for k in range(temperature.size):
    flat[k] += D_T
    reference[:, k] = (per_ray() - y0) / D_T
    flat[k] -= D_T
for name, d, start in [("refractive index", D_N, temperature.size), ("loss tangent", D_TAN, temperature.size + len(FREQ))]:
    data = np.asarray(ws.subsurf_spectral_field[name].data.data).reshape(-1)
    for iv in range(len(FREQ)):
        data[iv] += d
        reference[:, start + iv] = (per_ray() - y0) / d
        data[iv] -= d

for start, n in [(0, temperature.size), (temperature.size, len(FREQ)), (temperature.size + len(FREQ), len(FREQ))]:
    block, ref = jac[:, start : start + n], reference[:, start : start + n]
    assert np.abs(ref).max() > 0, "every target must have derivatives for the test to mean anything"
    assert np.abs(block - ref).max() <= 2e-4 * np.abs(ref).max(), (start, np.abs(block - ref).max(), np.abs(ref).max())

# %% 5. A facet tilted by a slope across the ray's azimuth
SLOPE = np.tan(np.radians(10.0))
ELEVATION_GRID = np.array([-0.05, 0.05])  # Beyond the nodes, where the normal is taken by differences


def elevation(lat):
    return SLOPE * np.radians(lat) * ws.surf_field.ellipsoid[0]


ws.surf_field[A.SurfaceKey("h")] = A.GeodeticField2(
    data=np.repeat(elevation(ELEVATION_GRID)[:, None], 2, axis=1),
    grid_names=["lat", "lon"],
    grids=[ELEVATION_GRID, ELEVATION_GRID],
)
ws.subsurf_spectral_rad_fieldVDisort(depth_profile=DEPTHS)
ray(LAT[0], LON[1], los=(40.0, 100.0), alt=ws.surf_field(LAT[0], LON[1]).elevation)
expected = per_ray()
got, _ = from_field()
assert np.allclose(got, expected, rtol=1e-7, atol=1e-6 * expected[:, 0].max()), (got, expected)
assert np.all(np.abs(got[:, 2]) > 1e-4 * got[:, 0]), "the tilt must turn the polarization for the test to mean anything"
ws.surf_field[A.SurfaceKey("h")] = 0.0

# %% 6. Across +-180 degrees, on a longitude grid that goes around
AROUND = np.arange(-180.0, 180.0, 45.0)
D, LA, LO = np.meshgrid(depth, LAT, AROUND, indexing="ij")
ws.subsurf_field[A.SubsurfaceKey("t")] = A.GeodeticField3(
    data=230.0 + 90.0 * np.exp(D / 0.04) + 20.0 * np.cos(np.radians(LO)),
    grid_names=["alt", "lat", "lon"],
    grids=[depth, LAT, AROUND],
)
ws.subsurf_field[A.SubsurfaceKey("t")].lon_low = ws.subsurf_field[A.SubsurfaceKey("t")].lon_upp = "Linear"
ws.lon_grid = AROUND
ws.subsurf_spectral_rad_fieldVDisort(depth_profile=DEPTHS)
for lon in (160.0, -170.0):
    ray(0.0, lon)
    expected = per_ray()
    got, _ = from_field()
    assert np.allclose(got, expected, rtol=5e-6, atol=1e-30), (lon, got, expected)

# %% The field, in Rayleigh-Jeans brightness temperature
if "ARTS_HEADLESS" not in os.environ:
    import matplotlib.pyplot as plt

    COLORS = ["#257de0", "#f47230"]  # One per frequency
    TEXT, MUTED, GRID = "#191919", "#666666", "#e6e6e6"
    to_tb = A.constants.c**2 / (2 * A.constants.k * FREQ**2)  # Radiance to brightness temperature, per frequency

    data = np.asarray(field.data)[0, :, :, :, 0]  # [lat, lon, zenith, frequency, stokes], the first azimuth
    jac_t = np.array([np.asarray(j.data)[0, :, :, :, 0] for j in field_jac[: temperature.size]])
    jac_t = jac_t.reshape(*temperature.shape, *data.shape)  # [depth, lat, lon] of the temperature, then as data
    tb = data[..., 0] * to_tb

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), facecolor="white")
    for ax in axes:
        ax.grid(color=GRID, lw=0.6)
        ax.tick_params(colors=MUTED, labelsize=9)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)

    ax = axes[0]
    for iv, f in enumerate(FREQ):
        for (i, j), style, corner in [((0, 0), "-", "coldest"), ((-1, -1), "--", "warmest")]:
            ax.plot(ZEN, tb[i, j, :, iv], style, color=COLORS[iv], lw=2, label=f"{f / 1e9:.0f} GHz, {corner} node")
    ax.set_xlabel("zenith angle of the direction within [deg]", color=MUTED)
    ax.set_ylabel("radiance within towards the interface [K]", color=MUTED)
    ax.set_title("Radiance within, at two nodes", loc="left", fontsize=11, color=TEXT)
    ax.legend(frameon=False)

    ax = axes[1]
    for iv, f in enumerate(FREQ):
        ax.plot(ZEN, 100 * data[0, 0, :, iv, 1] / data[0, 0, :, iv, 0], color=COLORS[iv], lw=2, label=f"{f / 1e9:.0f} GHz")
    ax.set_xlabel("zenith angle of the direction within [deg]", color=MUTED)
    ax.set_ylabel("Q / I [%]", color=MUTED)
    ax.set_title("Polarization within, from the interface", loc="left", fontsize=11, color=TEXT)
    ax.legend(frameon=False)

    ax = axes[2]
    for iv, f in enumerate(FREQ):
        for u, style in [(0, "-"), (-1, "--")]:
            ax.plot(
                jac_t[:, 0, 0, 0, 0, u, iv, 0] * to_tb[iv],
                depth,
                style,
                color=COLORS[iv],
                lw=2,
                marker="o",
                ms=3,
                label=f"{f / 1e9:.0f} GHz, {ZEN[u]:.0f}° from the vertical",
            )
    ax.set_yscale("symlog", linthresh=1e-3)
    ax.set_xlabel("derivative by the temperature of each level of its grid [K/K]", color=MUTED)
    ax.set_ylabel("depth [m]", color=MUTED)
    ax.set_title("Where the radiance within comes from", loc="left", fontsize=11, color=TEXT)
    ax.legend(frameon=False)

    fig.suptitle(
        f"The kept subsurface spectral radiance field: {len(LAT)} x {len(LON)} columns, {ZEN.size} zenith angles",
        x=0.06,
        ha="left",
        fontsize=13,
        color=TEXT,
    )
    fig.tight_layout()
    plt.show()
