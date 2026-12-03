"""The ground footprint of a SensorBuilder that moves during its integration

A radiometer 100 km above the Moon looks 40 degrees off nadir with a Gaussian
beam whose half-power footprint would be 500 m wide at nadir, either across its
track to the east or forward along it.  It flies north at 2 km/s.  The builder
samples the motion: each placement starts at pos and ends at end_pos, and is
sampled at K evenly spaced sub-placements, both ends included, whose elements
are averaged.

The test intersects every line of sight of the sensor with the lunar ellipsoid.
The element's weight of each line of sight over the ground area of its cell of
the beam, its solid angle times the squared range over the cosine of the
incidence angle, is the weight of the measurement per km² of ground there: the
footprint.

1. Every footprint holds the whole weight of its element: it integrates to 1.
2. Not moving, the footprint is the beam at the range of the surface: its
   half-power width is the nadir width times the range over the altitude
   across the direction to the sensor, and that over the cosine of the
   incidence angle along it.
3. Looking forward turns the footprint by 90 degrees: its widths along and
   across the track swap with those of looking across.
4. Moving smears the footprint along the track only.
5. K equal sub-placements from start to end, both included, average the
   footprint over the motion and half a sample spacing beyond either end: with
   enough of them, a footprint that moves L is the footprint that does not
   move averaged over L K / (K - 1).  Too few leave dips between them.

Without ARTS_HEADLESS, the footprints are plotted: looking across the track
for 0.1 s and for 1 s with K from 2 to 21, and looking forward for 0.1 s.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from scipy.interpolate import LinearNDInterpolator
from scipy.special import erf

import pyarts3 as pyarts

A = pyarts.arts
G = A.geodetic

ALTITUDE = 100e3  # [m]
FOOTPRINT = 500.0  # The half-power width of the footprint if the radiometer looked at nadir [m]
OFF_NADIR = 40.0  # [deg]
ACROSS = 90.0  # The azimuth of the bore line of sight [deg] looking across the track, to the east
FORWARD = 0.0  # The azimuth of the bore line of sight [deg] looking forward, along the track
SPEED = 2e3  # Of the platform, north [m/s]
FREQUENCY = 280e9  # [Hz]
RINGS = 36  # Zenith offsets of the beam, from 0 to 3.5 standard deviations
AZIMUTHS = 120  # Azimuths of each ring of the beam
RESOLUTION = 5.0  # Of the maps [m]

# A one-hue sequential ramp for the weight density, and ordinal steps of it for K
RAMP = ["#ffffff", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
DENSITY = LinearSegmentedColormap.from_list("density", RAMP)
K_COLORS = ["#84b9f3", "#519ced", "#2370cd", "#1757ac", "#0e3d7e"]
STATIONARY = "#666666"
BORESIGHT = "#f47230"
TEXT = "#191919"
MUTED = "#666666"


# %% The instrument and its placements


def beam_offsets():
    """The standard deviation of the beam and its zenith offsets from the boresight [deg]"""
    fwhm = 2.0 * np.degrees(np.arctan(0.5 * FOOTPRINT / ALTITUDE))
    std = fwhm / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    return std, np.linspace(0.0, 3.5 * std, RINGS)


def instrument():
    """One channel behind a Gaussian beam, sampled finely enough to draw its footprint"""
    std, zenith = beam_offsets()
    antenna = A.sensors.GaussianAntenna(A.ZenGrid(zenith), std, AZIMUTHS)
    return A.SensorBuilder([A.sensors.DiracChannel(FREQUENCY)], antenna)


def place(builder, ell, azimuth, duration, samples):
    """The builder off nadir towards azimuth [deg], flying north for duration [s] in samples sub-placements, or not
    moving for samples 1"""
    pos = [[ALTITUDE, 0.0, 0.0]]
    los = [[180.0 - OFF_NADIR, azimuth]]
    if samples == 1:
        return builder(pos, los, ell, "stationary")

    end_lat = np.degrees(SPEED * duration / (ell[0] + ALTITUDE))
    return builder(pos, los, ell, f"K = {samples}", samples=samples, end_pos=[[ALTITUDE, end_lat, 0.0]])


# %% From the sensor to the ground


def surface_hit(pos, los, ell):
    """Where the line of sight meets the surface [ECEF m], and the distance to it [m] and its incidence cosine"""
    ecef, decef = G.geodetic_los2ecef(pos, los, ell)
    distance = G.intersection_altitude(ecef, decef, ell, 0.0)
    hit = np.asarray(ecef) + distance * np.asarray(decef)
    _, lat, lon = np.asarray(G.ecef2geodetic(hit, ell))
    return hit, distance, -np.asarray(G.ecef2enu(decef, lat, lon))[2]


def ground(sensor, ell, ref):
    """East and north [km] from the point ref [ECEF m, lat deg, lon deg] where each line of sight of the sensor meets
    the surface, and the ground area per solid angle there [km²/sr]"""
    ref_ecef, ref_lat, ref_lon = ref
    geometry = np.asarray(sensor.geometry)
    xy = np.empty((len(geometry), 2))
    area = np.empty(len(geometry))
    for i, (alt, lat, lon, za, aa) in enumerate(geometry):
        hit, distance, cos_incidence = surface_hit([alt, lat, lon], [za, aa], ell)
        xy[i] = np.asarray(G.ecef2enu(hit - ref_ecef, ref_lat, ref_lon))[:2]
        area[i] = distance**2 / cos_incidence
    return xy * 1e-3, area * 1e-6


def reference(builder, ell, azimuth):
    """The point where the boresight of the placement that does not move meets the surface"""
    sensor = place(builder, ell, azimuth, 0.0, 1)
    alt, lat, lon, za, aa = np.asarray(sensor.geometry)[0]
    hit, _, _ = surface_hit([alt, lat, lon], [za, aa], ell)
    _, hit_lat, hit_lon = np.asarray(G.ecef2geodetic(hit, ell))
    return hit, hit_lat, hit_lon


def solid_angles():
    """The solid angle [sr] of the cell of each line of sight of a placement: the boresight's cap and then rings of
    AZIMUTHS cells each, every ring reaching halfway to its neighbours, as the antenna's own cells do"""
    _, zenith = beam_offsets()
    z = np.radians(zenith)
    edges = np.concatenate([[0.0], 0.5 * (z[1:] + z[:-1]), [1.5 * z[-1] - 0.5 * z[-2]]])
    ring = 2.0 * np.pi * -np.diff(np.cos(edges))
    return np.concatenate([ring[:1], np.repeat(ring[1:] / AZIMUTHS, AZIMUTHS)])


def weights(sensor):
    """The weight of each line of sight in the element, of the intensity"""
    return np.asarray(sensor.elements[0].dense)[:, 0, 0]


def fwhm(x, y):
    """The full width at half maximum of the profile y(x), by linear interpolation at the crossings"""
    half = 0.5 * y.max()
    above = np.flatnonzero(y >= half)
    i0, i1 = above[0], above[-1]
    left = np.interp(half, [y[i0 - 1], y[i0]], [x[i0 - 1], x[i0]])
    right = np.interp(half, [y[i1 + 1], y[i1]], [x[i1 + 1], x[i1]])
    return right - left


class Footprint:
    """The footprint of the builder at one placement"""

    def __init__(self, builder, ell, azimuth, duration, samples):
        ref = reference(builder, ell, azimuth)
        sensor = place(builder, ell, azimuth, duration, samples)
        self.samples = samples
        self.xy, area = ground(sensor, ell, ref)

        # The direction from the footprint to the sensor where it starts, east and north
        start = np.asarray(G.geodetic2ecef([ALTITUDE, 0.0, 0.0], ell))
        to_sensor = np.asarray(G.ecef2enu(start - ref[0], ref[1], ref[2]))[:2]
        self.to_sensor = to_sensor / np.hypot(*to_sensor)
        self.distance = np.linalg.norm(start - ref[0])
        self.cos_incidence = surface_hit([ALTITUDE, 0.0, 0.0], [180.0 - OFF_NADIR, azimuth], ell)[2]
        self.density = weights(sensor) / (np.tile(solid_angles(), samples) * area)  # [1/km²]
        self.bore = self.xy[:: len(self.xy) // samples]  # The first line of sight of each sub-placement

    def on(self, east, north):
        """The weight per km² on the grid [north, east] [km], the sum over the sub-placements, whose weights already
        carry the 1/K of the mean, of each one's interpolated linearly between its lines of sight, and its cuts"""
        self.east, self.north = east, north
        n = len(self.xy) // self.samples
        E, N = np.meshgrid(east, north)
        self.map = np.zeros(E.shape)
        for k in range(self.samples):
            part = slice(k * n, (k + 1) * n)
            self.map += LinearNDInterpolator(self.xy[part], self.density[part], fill_value=0.0)(E, N)

        # The cuts along the track through the boresight, and across it where the footprint peaks
        self.along = self.map[:, np.argmin(np.abs(east - self.bore[:, 0].mean()))]
        self.across = self.map[np.argmax(self.along)]
        self.fwhm_along = fwhm(north, self.along)
        self.fwhm_across = fwhm(east, self.across)
        return self


def grid_of(footprints):
    """East and north grids [km] that hold all lines of sight of the footprints"""
    xy = np.concatenate([fp.xy for fp in footprints])
    lo, hi = xy.min(axis=0), xy.max(axis=0)
    step = RESOLUTION * 1e-3
    return np.arange(lo[0], hi[0] + step, step), np.arange(lo[1], hi[1] + step, step)


# %% Plotting


def style(ax):
    ax.tick_params(colors=MUTED, labelsize=9, length=3)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#cccccc")
        ax.spines[side].set_linewidth(0.8)


def draw_map(ax, fp, vmax, title):
    extent = [fp.east[0], fp.east[-1], fp.north[0], fp.north[-1]]
    image = ax.imshow(fp.map, origin="lower", extent=extent, cmap=DENSITY, vmin=0.0, vmax=vmax, aspect="equal")
    ax.contour(fp.east, fp.north, fp.map, levels=[0.5 * fp.map.max()], colors=TEXT, linewidths=1.0)
    ax.plot(fp.bore[:, 0], fp.bore[:, 1], "o", ms=5, color=BORESIGHT, mec="white", mew=1.2)
    ax.annotate(
        "",
        xy=(0.92, 0.92),
        xytext=(0.92, 0.72),
        xycoords="axes fraction",
        arrowprops={"arrowstyle": "-|>", "color": MUTED, "lw": 1.2},
    )
    ax.text(0.89, 0.82, "flight", transform=ax.transAxes, rotation=90, ha="center", va="center", color=MUTED, fontsize=8)
    tail = np.array([0.14, 0.78])
    ax.annotate(
        "",
        xy=tail + 0.1 * fp.to_sensor,
        xytext=tail,
        xycoords="axes fraction",
        arrowprops={"arrowstyle": "-|>", "color": MUTED, "lw": 1.2},
    )
    ax.text(*(tail + [0.0, 0.04]), "to sensor", transform=ax.transAxes, ha="center", va="bottom", color=MUTED, fontsize=8)
    ax.set_title(title, loc="left", fontsize=11, color=TEXT)
    ax.text(
        0.03,
        0.04,
        f"half power: {1e3 * fp.fwhm_across:.0f} m × {1e3 * fp.fwhm_along:.0f} m",
        transform=ax.transAxes,
        fontsize=8.5,
        color=TEXT,
        bbox={"boxstyle": "round,pad=0.3", "fc": "white", "ec": "none", "alpha": 0.85},
    )
    ax.set_xlabel("east, across track [km]", color=MUTED, fontsize=9)
    ax.set_ylabel("north, along track [km]", color=MUTED, fontsize=9)
    style(ax)
    return image


def draw_cuts(ax, footprints, colors, labels):
    for fp, color, label in zip(footprints, colors, labels):
        north = fp.north - fp.bore[:, 1].mean()
        ax.plot(north, fp.along / fp.along.max(), color=color, lw=2, label=f"{label}: {1e3 * fp.fwhm_along:.0f} m")
    ax.axhline(0.5, color="#cccccc", lw=0.8, zorder=0)
    ax.grid(axis="y", color="#eeeeee", lw=0.6)
    ax.set_ylim(0.0, 1.05)
    ax.set_ylabel("weight per area, to its peak", color=MUTED, fontsize=9)
    ax.set_xlabel("distance from the centre of the motion [km]", color=MUTED, fontsize=9)
    ax.set_title("Along the track, through the boresight", loc="left", fontsize=11, color=TEXT)
    ax.legend(
        title="half-power width along track",
        title_fontsize=8.5,
        fontsize=8.5,
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.16),
        ncol=min(3, len(footprints)),
    )
    style(ax)


def colorbar(fig, image, cax):
    bar = fig.colorbar(image, cax=cax)
    bar.set_label("weight per km²", color=MUTED, fontsize=9)
    bar.ax.tick_params(colors=MUTED, labelsize=8)
    bar.outline.set_visible(False)


def smeared(x, fwhm_still, length):
    """A Gaussian profile of half-power width fwhm_still averaged over length centred at x = 0 [km], to its peak"""
    a = np.sqrt(2.0) * fwhm_still / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    profile = erf((x + 0.5 * length) / a) - erf((x - 0.5 * length) / a)
    return profile / profile.max()


def check(still, short, long, ahead, ahead_short):
    step = (RESOLUTION * 1e-3) ** 2
    for fp in [still, short, ahead, ahead_short, *long.values()]:
        assert np.isclose(fp.map.sum() * step, 1.0, atol=2e-3), f"The footprint holds {fp.map.sum() * step} of its weight"

    # Not moving, the beam at the range of the surface, stretched along the direction to the sensor
    across = FOOTPRINT * 1e-3 * still.distance / ALTITUDE
    assert np.isclose(still.fwhm_along, across, rtol=5e-3), (still.fwhm_along, across)
    assert np.isclose(still.fwhm_across, across / still.cos_incidence, rtol=5e-3), (still.fwhm_across, across)

    # Looking forward turns the footprint
    assert np.isclose(ahead.fwhm_along, still.fwhm_across, rtol=5e-3), (ahead.fwhm_along, still.fwhm_across)
    assert np.isclose(ahead.fwhm_across, still.fwhm_along, rtol=5e-3), (ahead.fwhm_across, still.fwhm_along)

    # Moving smears along the track only, as the footprint averaged over L K / (K - 1)
    for moving, not_moving in [(short, still), (ahead_short, ahead), *[(fp, still) for fp in long.values()]]:
        assert np.isclose(moving.fwhm_across, not_moving.fwhm_across, rtol=1e-2), (moving.fwhm_across, not_moving)
        assert moving.fwhm_along > not_moving.fwhm_along

    # Enough sub-placements give the footprint averaged over L K / (K - 1); too few leave dips between them
    def deviation(fp):
        north = fp.north - fp.bore[:, 1].mean()
        length = np.ptp(fp.bore[:, 1]) * fp.samples / (fp.samples - 1)
        return np.abs(fp.along / fp.along.max() - smeared(north, still.fwhm_along, length)).max()

    for k, tolerance in [(9, 1e-2), (21, 3e-3)]:
        assert deviation(long[k]) < tolerance, (k, deviation(long[k]))
    for k in (2, 3):
        assert deviation(long[k]) > 0.2, (k, deviation(long[k]))


def main():
    ws = pyarts.Workspace()
    ws.surf_fieldPlanet(option="Moon")
    ell = ws.surf_field.ellipsoid
    builder = instrument()

    # Looking across the track, 0.1 s at 2 km/s
    still = Footprint(builder, ell, ACROSS, 0.0, 1)
    short = Footprint(builder, ell, ACROSS, 0.1, 5)
    east, north = grid_of([still, short])
    still.on(east, north)
    short.on(east, north)

    # Looking across the track, a 1 s integration, sampled with more and more sub-placements
    long = {k: Footprint(builder, ell, ACROSS, 1.0, k) for k in (2, 3, 5, 9, 21)}
    east, north = grid_of(long.values())
    for fp in long.values():
        fp.on(east, north)

    # Looking forward, 0.1 s at 2 km/s
    ahead = Footprint(builder, ell, FORWARD, 0.0, 1)
    ahead_short = Footprint(builder, ell, FORWARD, 0.1, 5)
    east, north = grid_of([ahead, ahead_short])
    ahead.on(east, north)
    ahead_short.on(east, north)

    check(still, short, long, ahead, ahead_short)

    if "ARTS_HEADLESS" in os.environ:
        return

    fig = plt.figure(figsize=(15, 16), facecolor="white")
    grid = fig.add_gridspec(
        3, 5, width_ratios=[1, 1, 0.05, 0.12, 1.25], height_ratios=[1, 1.45, 1.25], wspace=0.3, hspace=0.6
    )

    vmax = still.map.max()
    draw_map(fig.add_subplot(grid[0, 0]), still, vmax, "Across the track, not moving")
    image = draw_map(fig.add_subplot(grid[0, 1]), short, vmax, "Across, 0.1 s at 2 km/s, K = 5")
    colorbar(fig, image, fig.add_subplot(grid[0, 2]))
    draw_cuts(fig.add_subplot(grid[0, 4]), [still, short], [STATIONARY, "#2370cd"], ["not moving", "0.1 s, K = 5"])

    vmax = long[21].map.max()
    draw_map(fig.add_subplot(grid[1, 0]), long[3], vmax, "Across, 1 s, K = 3")
    colorbar(fig, draw_map(fig.add_subplot(grid[1, 1]), long[21], vmax, "Across, 1 s, K = 21"), fig.add_subplot(grid[1, 2]))
    draw_cuts(fig.add_subplot(grid[1, 4]), list(long.values()), K_COLORS, [f"K = {k}" for k in long])

    vmax = ahead.map.max()
    draw_map(fig.add_subplot(grid[2, 0]), ahead, vmax, "Forward, along the track, not moving")
    image = draw_map(fig.add_subplot(grid[2, 1]), ahead_short, vmax, "Forward, 0.1 s at 2 km/s, K = 5")
    colorbar(fig, image, fig.add_subplot(grid[2, 2]))
    draw_cuts(
        fig.add_subplot(grid[2, 4]), [ahead, ahead_short], [STATIONARY, "#2370cd"], ["not moving", "0.1 s, K = 5"]
    )

    fig.suptitle(
        f"Footprint of a SensorBuilder moving during its integration: {ALTITUDE / 1e3:.0f} km above the Moon, "
        f"{OFF_NADIR:.0f}° off nadir, a beam {FOOTPRINT:.0f} m wide at nadir",
        x=0.06,
        y=0.93,
        ha="left",
        fontsize=13,
        color=TEXT,
    )
    plt.show()


if __name__ == "__main__":
    main()
