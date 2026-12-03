from dataclasses import dataclass

import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import eigh

from .grid import RadialGrid


def interior_bsplines(grid: RadialGrid, r):
    """B_i(r), B_i'(r), B_i''(r) of the S = N - 2 interior B-splines, shape r.shape + (S,)."""
    splines = BSpline(grid.knots, np.eye(grid.n_splines)[:, 1:-1], grid.degree)
    return splines(r), splines.derivative(1)(r), splines.derivative(2)(r)


def dkb_basis(grid: RadialGrid, kappa, mass, r):
    """
    Large and small components of the 2S DKB basis functions and their derivatives at r:
        u_i     = (B_i,                          (B_i' + kappa/r B_i) / 2m)
        u_{S+i} = ((B_i' - kappa/r B_i) / 2m,    B_i)
    """
    b0, b1, b2 = interior_bsplines(grid, r)
    k_r = kappa / r[..., None]
    k_r2 = kappa / r[..., None] ** 2
    h = 0.5 / mass

    large = np.concatenate([b0, h * (b1 - k_r * b0)], axis=-1)
    small = np.concatenate([h * (b1 + k_r * b0), b0], axis=-1)
    d_large = np.concatenate([b1, h * (b2 - k_r * b1 + k_r2 * b0)], axis=-1)
    d_small = np.concatenate([h * (b2 + k_r * b1 - k_r2 * b0), b1], axis=-1)
    return large, small, d_large, d_small


def rayleigh_ritz_matrices(large, small, d_large, d_small, r, weights, kappa, potential, mass):
    """H_ij = <u_i|H|u_j>, C_ij = <u_i|u_j> by quadrature over the points r with weights."""
    def integral(left, right):
        return left.T @ (weights[:, None] * right)

    v = potential[:, None]
    k_r = kappa / r[:, None]
    h11 = integral(large, (v + mass) * large)
    h12 = integral(large, k_r * small - d_small)
    h21 = integral(small, k_r * large + d_large)
    h22 = integral(small, (v - mass) * small)
    hamiltonian = h11 + h12 + h21 + h22
    overlap = integral(large, large) + integral(small, small)
    return 0.5 * (hamiltonian + hamiltonian.T), overlap


@dataclass
class DiracSpectrum:
    """
    energies     : all eigenvalues E (rest mass included), ascending
    coefficients : column n gives the B-spline coefficients of state n over all N splines, [0, c_1..c_S, 0, 0, c_{S+1}..c_{2S}, 0]
    """
    grid: RadialGrid
    kappa: int
    mass: float
    energies: np.ndarray
    coefficients: np.ndarray

    def bound_states(self):
        return np.where((self.energies > 0) & (self.energies < self.mass))[0]

    def binding_energies(self):
        return self.mass - self.energies[self.bound_states()]

    def dkb_coefficients(self):
        """Coefficients of the 2S DKB basis functions (the zeros of the dropped splines removed)."""
        n = self.grid.n_splines
        return np.concatenate([self.coefficients[1:n - 1], self.coefficients[n + 1:2 * n - 1]])

    def _large_and_small(self, r, dkb_coefficients):
        large, small, _, _ = dkb_basis(self.grid, self.kappa, self.mass, np.asarray(r, dtype=float))
        return large @ dkb_coefficients, small @ dkb_coefficients

    def wavefunction(self, state, r):
        """G(r), F(r) of eigenstate `state`."""
        return self._large_and_small(r, self.dkb_coefficients()[:, state])

    def norms(self):
        """\\int (G^2 + F^2) dr of every state by quadrature."""
        g, f = self._large_and_small(self.grid.r, self.dkb_coefficients())
        return np.einsum("ijn,ij->n", g**2 + f**2, self.grid.weights)


def solve_dirac(grid: RadialGrid, kappa, potential, mass=1.0):
    """potential: V(r) as a callable, or its values on grid.r."""
    r = grid.r.ravel()
    v = potential(grid.r) if callable(potential) else np.asarray(potential)
    basis = dkb_basis(grid, kappa, mass, r)
    hamiltonian, overlap = rayleigh_ritz_matrices(*basis, r, grid.weights.ravel(), kappa, v.ravel(), mass)
    energies, dkb_coefficients = eigh(hamiltonian, overlap)

    s = grid.n_splines - 2
    coefficients = np.insert(dkb_coefficients, [0, s, s, 2 * s], 0.0, axis=0)
    return DiracSpectrum(grid, kappa, mass, energies, coefficients)
