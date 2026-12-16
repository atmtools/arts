"""
Visualize the decomposed antenna and channel weights for different antenna patterns.

An antenna at 15 Earth radii from Earth's center (altitude 14 R_earth above
the surface at 0 km) observes the nadir and the eastern limb.  This example
compares GaussianProjectionSampler, GaussianAntenna, and
GaussianRectangularAntenna by reporting the number of sampled lines of sight
and plotting their pure (gain) weights, area (solid angle) weights, normalized
beam weights, polarized weights, and channel frequency weights one by one.
"""

import os

import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse
import numpy as np
import pyarts3 as pa

sensors = pa.arts.sensors

# %% In-place settings — modify these to explore different configurations
ws = pa.Workspace()
pa.data.download()
ws.abs_speciesSet(species=["O2-66", "H2O-PWR98"])
ws.ReadCatalogData()
ws.abs_bandsSelectFrequencyByLine(fmin=118e9, fmax=119e9)
ws.abs_bandsSetZeeman(species="O2-66", fmin=118e9, fmax=119e9)
ws.WignerInit()
ws.spectral_propmat_agendaAuto()
ws.surf_fieldPlanet(option="Earth")
ws.surf_field["t"] = 300.0
toa = 100e3
ws.atm_fieldRead(toa=toa, basename="planets/Earth/afgl/tropical/", missing_is_zero=1)
ws.atm_fieldIGRF(time="2000-03-11 14:39:37")
ws.ray_path_observer_agendaSetGeometric()
ws.spectral_rad_transform_operator = "Tb"
ell = ws.surf_field.ellipsoid

# Antenna at 15 Earth radii from Earth's center, pointing at the eastern limb
earth_radius = ell[0]
pos = [14.0 * earth_radius, 0.0, 0.0]
limb_x = float(np.degrees(np.arcsin(ell[0] / (ell[0] + pos[0]))))
limb_y = float(np.degrees(np.arcsin(ell[1] / (ell[1] + pos[0]))))
atm_x = float(np.degrees(np.arcsin((ell[0] + toa) / (ell[0] + pos[0]))))
atm_y = float(np.degrees(np.arcsin((ell[1] + toa) / (ell[1] + pos[0]))))
bore_los = [180.0 - limb_x, 90.0]
roll = 30.0  # [deg]

# Beam width [deg] (at 15 R_earth from Earth's center, the limb is ~3.8 deg
# from nadir)
std = 0.5
max_std = 3.0 * std
n = 36

# Grids for GaussianProjectionSampler (full planetary disk).  The endpoints are
# padded slightly beyond the surface and TOA so the limb sampler includes both
# boundary shells.
altitudes = np.append(-0.1, np.append(np.linspace(0.1, toa - 0.1e3, 101), toa + 0.1e3))
n_disk = n
n_azi = n

# Grids for GaussianAntenna (rings) 
zen_rings = np.linspace(0.0, max_std, n)
azi_ring_size = n

# GaussianRectangularAntenna (tangent-plane grid)
rect_t = np.linspace(-1.0, 1.0, n)
rect_offsets = np.sign(rect_t) * (rect_t**2) * max_std

# Channels: polarized 118 GHz O2 line and unpolarized 183 GHz H2O line
def make_gaussian_channel(center, std_freq, pol_state, n=9, m=3):
    ch = sensors.GaussianChannel(
        np.linspace(center - m * std_freq, center + m * std_freq, n),
        center,
        std_freq,
    )
    ch.polarization.state = pol_state
    return ch


channel_118 = make_gaussian_channel(118.75e9, 0.5e9, [1.0, 1.0, 0.0, 0.0])
channel_183 = make_gaussian_channel(183.31e9, 0.5e9, [1.0, 0.0, 0.0, 0.0])
channel = channel_118  # Used for the polarization & quadrature weight plots

# %% Build the antenna patterns
antennas = {
    "GaussianProjectionSampler": sensors.GaussianProjectionSampler(altitudes, n_disk, n_azi, std, max_std),
    "GaussianAntenna": sensors.GaussianAntenna(zen_rings, std, azi_grid_size=azi_ring_size),
    "GaussianRectangularAntenna": sensors.GaussianRectangularAntenna(rect_offsets, rect_offsets, std),
}

# %% Sample each antenna, build a Sensor, report point counts, and plot decomposed weights
q = channel.quadrature()
freq_grid = np.array(q.grids[0])
chan_weights = np.array(q.data)
chan_weights /= np.sum(chan_weights)
print(f"Channel quadrature: {len(freq_grid)} frequency points")


def to_tangent_xy(geometry):
    """Project nadir-centered LOS angles onto local East/North offset [deg]."""
    arr = np.asarray(geometry)
    za = arr[:, 3]
    aa = arr[:, 4]
    r = np.abs(180.0 - za)
    x = r * np.sin(np.radians(aa))
    y = r * np.cos(np.radians(aa))
    return x, y


def plot_case(case_label, case_bore_los, circle_center):
    print(f"\n--- {case_label} (bore_los={case_bore_los}) ---")
    sampled = {}
    for name, antenna in antennas.items():
        samples = antenna.sample(pos, case_bore_los, ell, roll=roll)
        sensor = pa.arts.SensorBuilder([channel], antenna)(pos, case_bore_los, ell, roll=roll)
        sensor.check()
        sampled[name] = samples
        print(f"{name}: {len(samples.geometry)} LOS points, {len(sensor.elements)} sensor element(s)")

    fig, axes = plt.subplots(len(antennas), 4, figsize=(16, 4 * len(antennas)), sharex=True, sharey=True)

    for row, (name, samples) in enumerate(sampled.items()):
        x, y = to_tangent_xy(samples.geometry)
        pol = np.array([[s[0], s[1], s[2], s[3]] for s in samples.polarized_weights(channel.polarization.state, roll=roll)])
        q_over_i = pol[:, 1] / pol[:, 0]

        stages = [
            ("Pure weights (gain)", samples.pure_weights, "viridis"),
            ("Area weights (solid angle [sr])", samples.area_weights, "plasma"),
            ("Beam weights (normalized)", samples.beam_weights, "cividis"),
            ("Polarized weights (Q / I)", q_over_i, "coolwarm"),
        ]

        for col, (title, values, cmap) in enumerate(stages):
            ax = axes[row, col]
            sc = ax.scatter(x, y, c=values, cmap=cmap, s=28, edgecolors="k", linewidths=0.3)
            ax.add_patch(
                Ellipse(
                    (0.0, 0.0), 2.0 * limb_x, 2.0 * limb_y, fill=False, edgecolor="tab:red", linewidth=1.4, label="Planet limb"
                )
            )
            ax.add_patch(
                Ellipse(
                    (0.0, 0.0),
                    2.0 * atm_x,
                    2.0 * atm_y,
                    fill=False,
                    edgecolor="tab:orange",
                    linestyle=":",
                    linewidth=1.4,
                    label="100 km TOA",
                )
            )
            ax.add_patch(
                Circle(circle_center, std, fill=False, edgecolor="black", linestyle="--", linewidth=1.2, label="1 std")
            )
            fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
            if row == 0:
                ax.set_title(title)
            if row == 0 and col == 0:
                ax.legend(loc="upper right", fontsize="small")
            if col == 0:
                ax.set_ylabel(f"{name}\n({len(samples.geometry)} pts)\nNorth offset [deg]")
            if row == len(antennas) - 1:
                ax.set_xlabel("East offset [deg]")
            ax.set_aspect("equal")

    fig.suptitle(
        f"{case_label}: Decomposed Antenna Weights at 15 R_earth (std={std} deg, max_std={max_std} deg, roll={roll} deg)"
    )
    fig.tight_layout()


plot_case("Eastern limb", bore_los, (limb_x, 0.0))
plot_case("Nadir", [180.0, 0.0], (0.0, 0.0))

# %% Plot the channel frequency weights
fig_chan, ax_chan = plt.subplots(figsize=(6, 3.5))
ax_chan.stem((np.array(freq_grid) - 118.75e9) / 1e9, chan_weights)
ax_chan.set_xlabel("Frequency offset from 118.75 GHz [GHz]")
ax_chan.set_ylabel("Channel weight")
ax_chan.set_title(f"Channel Quadrature Weights ({len(freq_grid)} points)")
fig_chan.tight_layout()

# %% Simulate tropical atmosphere Tb spectra for the four cases:
# (Eastern limb, Nadir) x (118.75 GHz O2 polarized, 183.31 GHz H2O unpolarized)
def make_dirac_channel(freq, pol_state):
    ch = sensors.DiracChannel(freq)
    ch.polarization.state = pol_state
    return ch


line_f0_118 = 118750348044.712
spec_offsets_118 = np.linspace(-10e6, 10e6, 41)
spec_offsets_183 = np.linspace(-1.5e9, 1.5e9, 31)
spec_channels_118 = [make_dirac_channel(line_f0_118 + df, [1.0, 1.0, 0.0, 0.0]) for df in spec_offsets_118]
spec_channels_183 = [make_dirac_channel(183.31e9 + df, [1.0, 0.0, 0.0, 0.0]) for df in spec_offsets_183]
spec_channels = spec_channels_118 + spec_channels_183

pointings = [
    ("Eastern limb", bore_los),
    ("Nadir", [180.0, 0.0]),
]

ws.measurement_sensorsInit()
keys = []
for case_label, case_bore_los in pointings:
    for name, antenna in antennas.items():
        builder = pa.arts.SensorBuilder(spec_channels, antenna)
        ws.measurement_sensorsAddSensorBuilder(pos=[pos], los=[case_bore_los], roll=[roll], sensor_builder=builder)
        keys.append((case_label, name))

ws.measurement_vecFromSensor()
results = ws.measurement_sensors.split(ws.measurement_vec)

n_118 = len(spec_offsets_118)
fig_spec, axes_spec = plt.subplots(2, 2, figsize=(12, 8), sharex="col")
band_info = [
    ("118.75 GHz O2 (Zeeman, pol)", slice(0, n_118), spec_offsets_118 / 1e6, "Frequency offset [MHz]"),
    ("183.31 GHz H2O (unpol)", slice(n_118, len(spec_channels)), spec_offsets_183 / 1e9, "Frequency offset [GHz]"),
]

print("\n--- Tropical atmosphere Tb [K] (band-mean) ---")
print(f"{'Pointing':<14} {'Antenna':<28} {'118 GHz O2 (Zeeman)':>21} {'183 GHz H2O (unpol)':>21}")
for (case_label, name), spectrum in zip(keys, results):
    row = 0 if case_label == "Eastern limb" else 1
    tb_118 = np.asarray(spectrum[:n_118])
    tb_183 = np.asarray(spectrum[n_118:])
    print(f"{case_label:<14} {name:<28} {np.mean(tb_118):21.3f} {np.mean(tb_183):21.3f}")

    for col, (band_title, sl, xgrid, xlabel) in enumerate(band_info):
        ax = axes_spec[row, col]
        ax.plot(xgrid, np.asarray(spectrum[sl]), label=name)
        if row == 0:
            ax.set_title(band_title)
        if col == 0:
            ax.set_ylabel(f"{case_label}\nTb [K]")
        if row == 1:
            ax.set_xlabel(xlabel)

for ax in axes_spec.flat:
    ax.grid(True, alpha=0.3)
axes_spec[0, 0].legend(fontsize="small")
fig_spec.suptitle(f"Tropical Atmosphere Spectra at 15 R_earth (std={std} deg, max_std={max_std} deg, roll={roll} deg)")
fig_spec.tight_layout()

if "ARTS_HEADLESS" not in os.environ:
    plt.show()
