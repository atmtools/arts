import numpy as np

from pyarts3 import arts


def _to_array(value) -> np.ndarray:
    return np.asarray(value)


results = {}

n_surface = [0.0, 0.0, 1.0]

Rv = 0.3 + 0.2j
Rh = -0.1 + 0.7j

actual = _to_array(arts.rtepack.fresnel_reflectance(Rv, Rh))
# |Rv|^2 = 0.13, |Rh|^2 = 0.5 and Rh conj(Rv) = 0.11 + 0.23j
expected = np.array(
    [
        [0.315, -0.185, 0.0, 0.0],
        [-0.185, 0.315, 0.0, 0.0],
        [0.0, 0.0, 0.11, 0.23],
        [0.0, 0.0, -0.23, 0.11],
    ]
)

print("Fresnel reflectance matrix (expected):\n", expected)
print("Fresnel reflectance matrix (actual):\n", actual)

assert np.allclose(actual, expected, rtol=1e-12, atol=1e-15)
results["fresnel_matrix"] = (actual, expected)


straight_in = [0.0, 0.0, -1.0]
straight_out = _to_array(
    arts.rtepack.specular_reflected_direction(straight_in, n_surface)
)
print("Specular reflection (normal incidence) computed:", straight_out)
print("Specular reflection (normal incidence) expected: [0.0, 0.0, 1.0]")
assert np.allclose(straight_out, [0.0, 0.0, 1.0])
results["specular_normal"] = straight_out

angle = np.pi / 6
oblique_in = [np.sin(angle), 0.0, -np.cos(angle)]
oblique_out = _to_array(
    arts.rtepack.specular_reflected_direction(oblique_in, n_surface)
)
expected_oblique = [np.sin(angle), 0.0, np.cos(angle)]
print("Specular reflection (oblique incidence) computed:", oblique_out)
print("Specular reflection (oblique incidence) expected:", expected_oblique)
assert np.allclose(oblique_out, expected_oblique, rtol=1e-12)
results["specular_oblique"] = oblique_out

Rv = 0.4 + 0.3j
Rh = 0.1 + 0.5j
k_inc = [0.0, 0.0, -1.0]

specular = _to_array(
    arts.rtepack.fresnel_reflectance_specular(Rv, Rh, k_inc, n_surface)
)
# |Rv|^2 = 0.25, |Rh|^2 = 0.26 and Rh conj(Rv) = 0.19 + 0.17j
fresnel = np.array(
    [
        [0.255, -0.005, 0.0, 0.0],
        [-0.005, 0.255, 0.0, 0.0],
        [0.0, 0.0, 0.19, 0.17],
        [0.0, 0.0, -0.17, 0.19],
    ]
)

# On a flat surface the planes of incidence and the meridional planes coincide, so the
# reflection between the meridional bases of the two rays is the Fresnel matrix itself
print("Specular Fresnel Mueller (computed):\n", specular)
print("Specular Fresnel Mueller (expected):\n", fresnel)
assert np.allclose(specular, fresnel, rtol=1e-12, atol=1e-15)
results["specular_flat"] = specular

Rv = 0.2 + 0.4j
Rh = -0.3 + 0.1j
angle = np.pi / 4
k_inc = [np.sin(angle), 0.0, -np.cos(angle)]


k_out = arts.rtepack.specular_reflected_direction(k_inc, n_surface)

specular = _to_array(
    arts.rtepack.fresnel_reflectance_specular(Rv, Rh, k_inc, n_surface)
)
nonspecular = _to_array(
    arts.rtepack.fresnel_reflectance_nonspecular(
        Rv, Rh, k_inc, k_out, n_surface
    )
)

print("Specular Fresnel Mueller (computed):\n", specular)
print("Nonspecular Fresnel Mueller (computed):\n", nonspecular)
assert np.allclose(specular, nonspecular, rtol=1e-12, atol=1e-15)
results["nonspecular_agreement"] = specular


# Fresnel transmission from within a medium of refractive index nr into vacuum


def fresnel(nr, theta):
    """The amplitude reflection coefficients of fresnel() from vacuum into nr at theta [rad]: Rv -> 1, Rh -> -1 for a
    perfect conductor"""
    c1 = np.cos(theta)
    c2 = np.sqrt(1 - (np.sin(theta) / nr) ** 2)
    return (nr * c1 - c2) / (nr * c1 + c2), (c1 - nr * c2) / (c1 + nr * c2)


nr = 1.7
theta = np.radians(30.0)
Rv, Rh = fresnel(nr, theta)

# From the wave amplitudes: the transmission coefficients of the fields from within (i) into vacuum (t), as a Jones
# matrix diag(tp, ts) turned into a Mueller matrix, with the beam factor (n_t cos t) / (n_i cos i) of the power that
# carries the radiance over n^2 across
cos_t = np.cos(theta)
cos_i = np.sqrt(1 - (np.sin(theta) / nr) ** 2)
tp = 2 * nr * cos_i / (cos_i + nr * cos_t)
ts = 2 * nr * cos_i / (nr * cos_i + cos_t)
beam = cos_t / (nr * cos_i)
from_amplitudes = beam * np.array(
    [
        [(tp**2 + ts**2) / 2, (tp**2 - ts**2) / 2, 0.0, 0.0],
        [(tp**2 - ts**2) / 2, (tp**2 + ts**2) / 2, 0.0, 0.0],
        [0.0, 0.0, tp * ts, 0.0],
        [0.0, 0.0, 0.0, tp * ts],
    ]
)
transmittance = _to_array(arts.rtepack.fresnel_transmittance(Rv, Rh))
assert np.allclose(transmittance, from_amplitudes, rtol=1e-12, atol=1e-15), (transmittance, from_amplitudes)
results["fresnel_transmittance"] = (transmittance, from_amplitudes)

# The refracted direction obeys Snell's law in the plane of the outgoing ray and the normal
k_out = np.array([np.sin(theta), 0.0, np.cos(theta)])
k_in = _to_array(arts.rtepack.refracted_direction(k_out, n_surface, nr))
assert np.isclose(np.linalg.norm(k_in), 1.0, rtol=1e-14)
assert np.isclose(np.hypot(k_in[0], k_in[1]) * nr, np.sin(theta), rtol=1e-12), k_in
assert abs(k_in[1]) < 1e-15 and k_in[2] > 0, k_in

# A tilted facet reflects and transmits unpolarized radiance of the same temperature on both sides into the same
# unpolarized radiance (Kirchhoff), whatever the bases of the rays
tilt = np.radians(15.0)
normal = np.array([np.sin(tilt) * np.cos(0.7), np.sin(tilt) * np.sin(0.7), np.cos(tilt)])
k_out = np.array([np.sin(theta) * np.cos(2.0), np.sin(theta) * np.sin(2.0), np.cos(theta)])
k_inc = k_out - 2 * (k_out @ normal) * normal
k_in = _to_array(arts.rtepack.refracted_direction(k_out, normal, nr))
Rv, Rh = fresnel(nr, np.arccos(k_out @ normal))
R = _to_array(arts.rtepack.fresnel_reflectance_specular(Rv, Rh, k_inc, normal))
T = _to_array(arts.rtepack.fresnel_transmittance_refracted(Rv, Rh, k_in, k_out, normal))
unpolarized = np.array([1.0, 0.0, 0.0, 0.0])
assert np.allclose(R @ unpolarized + T @ unpolarized, unpolarized, rtol=0, atol=1e-14), (R, T)
assert abs((T @ unpolarized)[2]) > 1e-3, "the tilt must turn the polarization for the test to mean anything"
results["fresnel_transmittance_refracted"] = (R, T)
