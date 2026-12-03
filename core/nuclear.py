import numpy as np
from scipy.integrate import quad
from scipy.special import erf, expit, roots_legendre

GAUSS_NODES_80, GAUSS_WEIGHTS_80 = roots_legendre(80)


def free_potential(r):
    return np.zeros_like(np.asarray(r, dtype=float))


def point_potential(r, zalpha):
    return -zalpha / np.asarray(r, dtype=float)


def uniform_sphere_potential(r, zalpha, radius):
    r = np.asarray(r, dtype=float)
    inside = -zalpha * (3.0 - (r / radius) ** 2) / (2.0 * radius)
    outside = -zalpha / np.maximum(r, radius)
    return np.where(r < radius, inside, outside)


def gaussian_potential(r, zalpha, rms_radius):
    r = np.asarray(r, dtype=float)
    k = np.sqrt(1.5) / rms_radius
    r_safe = np.where(r > 0, r, 1.0)
    return np.where(r > 0, -zalpha * erf(k * r_safe) / r_safe, -zalpha * 2.0 * k / np.sqrt(np.pi))


def fermi_profile(r, c, a):
    """Unnormalised two-parameter Fermi distribution 1 / (1 + exp((r - c) / a))."""
    return expit(-(np.asarray(r, dtype=float) - c) / a)


def fermi_normalization(c, a):
    """rho_0 with 4 pi rho_0 \\int r^2 fermi_profile dr = 1."""
    tolerance = 1.0e-14 * c
    integral, _ = quad(lambda r: r**2 * fermi_profile(r, c, a), 0, np.inf,
                       epsabs=tolerance, epsrel=tolerance)
    return 1.0 / (4.0 * np.pi * integral)


def gauss_legendre_integral(f, lower, upper):
    """\\int_lower^upper f(t) dt with 80 Gauss-Legendre points, for arrays of limits."""
    lower, upper = np.asarray(lower)[..., None], np.asarray(upper)[..., None]
    half_width = 0.5 * (upper - lower)
    t = half_width * (GAUSS_NODES_80 + 1.0) + lower
    return np.sum(f(t) * half_width * GAUSS_WEIGHTS_80, axis=-1)


def fermi_potential(r, zalpha, c, a):
    """
    V(r) = -4 pi Z alpha rho_0 [ (1/r) \\int_0^r t^2 rho(t) dt + \\int_r^inf t rho(t) dt ], with rho cut off at c + 34 a.
    """
    r = np.asarray(r, dtype=float)
    rho_0 = fermi_normalization(c, a)
    r_max = c + 34.0 * a
    r_clipped = np.minimum(r, r_max)

    inner = gauss_legendre_integral(lambda t: t**2 * fermi_profile(t, c, a), 0.0, r_clipped)
    inner = np.where(r <= r_max, inner, 1.0 / (4.0 * np.pi * rho_0))
    outer = gauss_legendre_integral(lambda t: t * fermi_profile(t, c, a), r_clipped, r_max)
    return -4.0 * np.pi * zalpha * rho_0 * (inner / r + outer)
