"""
DISORT takes more Fourier modes than Legendre moments.

The associated Legendre functions P_l^m vanish for m > l, so a phase function
of NLeg moments has no Fourier mode m >= NLeg.  Without a surface or boundary
radiance, nothing else has one either, so the radiance field is the same with
any number of modes from NLeg up.
"""

import numpy as np
from pyarts3 import arts, Workspace

EPS = np.finfo(float).eps
NLEG = 2

points = []
for altitude in (1000.0, 500.0, 0.0):
    point = arts.PropagationPathPoint()
    point.pos = [altitude, 0.0, 0.0]
    points.append(point)


def field(fourier_modes):
    ws = Workspace()
    ws.disort_settingsInit(
        freq_grid=[1e11],
        ray_path=points,
        quadrature_dimension=6,
        legendre_polynomial_dimension=NLEG,
        fourier_mode_dimension=fourier_modes,
    )
    s = ws.disort_settings
    s.optical_thicknesses = [[0.2, 0.6]]
    s.single_scattering_albedo = [[0.5, 0.9]]
    coefficients = np.zeros((1, 2, NLEG))
    coefficients[..., 0] = 1.0
    coefficients[..., 1] = 0.6
    s.legendre_coefficients = coefficients
    s.solar_source = [2.0]
    s.solar_zenith_angle = [60.0]
    ws.disort_spectral_rad_fieldCalc(azi_grid=[0.0, 70.0, 180.0])
    return np.array(ws.disort_spectral_rad_field.data)


reference = field(NLEG)
tolerance = 4 * EPS * np.abs(reference).max()
for fourier_modes in (NLEG + 1, 8):
    np.testing.assert_allclose(field(fourier_modes), reference, rtol=0, atol=tolerance, err_msg=f"{fourier_modes}")
