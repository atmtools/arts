"""
DISORT without scattering takes any number of Fourier modes.

Sunlight at 60 degrees zenith reaches a Lambertian surface of albedo A through
two purely absorbing layers.  Nothing comes down but the beam, and the
surface's reflection, A mu0 I0 exp(-tau_s / mu0) / pi in every direction, is
attenuated by exp(-(tau_s - tau) / mu) on its way up to the level at optical
depth tau.  The field is the same at every azimuth.  The tolerance is a few
ulp times the largest attenuation exponent, which amplifies rounding.
"""

import numpy as np
from pyarts3 import arts, Workspace

I0 = 2.0
ZENITH = 60.0
ALBEDO = 0.3
TAU = [0.2, 0.6]  # at the bottom of each layer
EPS = np.finfo(float).eps

points = []
for altitude in (1000.0, 500.0, 0.0):
    point = arts.PropagationPathPoint()
    point.pos = [altitude, 0.0, 0.0]
    points.append(point)

for fourier_modes in (1, 2, 3):
    ws = Workspace()
    ws.disort_settingsInit(
        freq_grid=[1e11],
        ray_path=points,
        quadrature_dimension=6,
        legendre_polynomial_dimension=fourier_modes,
        fourier_mode_dimension=fourier_modes,
    )
    s = ws.disort_settings
    s.optical_thicknesses = [TAU]
    s.single_scattering_albedo = [[0.0, 0.0]]
    coefficients = np.zeros((1, 2, fourier_modes))
    coefficients[..., 0] = 1.0
    s.legendre_coefficients = coefficients
    # The surface reflects the sun, so the sun is set first
    s.solar_source = [I0]
    s.solar_zenith_angle = [ZENITH]
    ws.disort_settingsSurfaceLambertian(value=ALBEDO)

    ws.disort_spectral_rad_fieldCalc(azi_grid=[0.0, 70.0, 180.0])
    field = ws.disort_spectral_rad_field
    data = np.array(field.data)[0]  # [level, azimuth, zenith]
    zen = np.array(field.zen_grid)
    up = zen < 90

    mu0 = np.cos(np.radians(ZENITH))
    tau = np.array([0.0] + TAU)
    mu = np.cos(np.radians(zen[up]))
    reflected = ALBEDO * mu0 * I0 * np.exp(-tau[-1] / mu0) / np.pi
    exponent = tau[-1] / mu0 + (tau[-1] - tau)[:, None] / mu[None, :]
    expected = reflected * np.exp(-(tau[-1] - tau)[:, None] / mu[None, :])
    rtol = 16 * EPS * (1 + exponent.max())

    for k in range(data.shape[1]):
        np.testing.assert_allclose(data[:, k][:, up], expected, rtol=rtol, err_msg=f"{fourier_modes} modes")
        np.testing.assert_allclose(data[:, k][:, ~up], 0.0, atol=rtol * reflected, err_msg=f"{fourier_modes} modes")
