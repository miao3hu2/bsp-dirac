from dataclasses import dataclass, field

import numpy as np
from scipy.special import roots_legendre


def relativistic_gamma(zalpha):
    return np.sqrt(1.0 - zalpha**2)


def break_points(r_nucleus, r_cavity, n_inside, n_points):
    """Linear spacing on [0, r_nucleus], geometric spacing on [r_nucleus, r_cavity]."""
    n_inside = int(n_inside)
    n_outside = n_points - n_inside
    inside = np.linspace(0.0, r_nucleus, n_inside)
    outside = r_nucleus * (r_cavity / r_nucleus) ** (np.arange(1, n_outside + 1) / n_outside)
    return np.concatenate([inside, outside])


def knot_sequence(points, order):
    return np.pad(points, (order - 1, order - 1), mode="edge")


@dataclass
class RadialGrid:
    knots: np.ndarray
    order: int = 9
    n_gauss: int = 20
    r: np.ndarray = field(init=False, repr=False)
    weights: np.ndarray = field(init=False, repr=False)

    def __post_init__(self):
        nodes, weights = roots_legendre(self.n_gauss)
        interval_edges = np.unique(self.knots)
        left = interval_edges[:-1, None]
        half_width = 0.5 * np.diff(interval_edges)[:, None]
        self.r = half_width * (nodes + 1.0) + left
        self.weights = half_width * weights

    @classmethod
    def for_atom(cls, zalpha, r_nucleus, n_points=100, n_inside=None,
                 cavity_factor=500.0, order=9, n_gauss=20):
        """Cavity radius = cavity_factor * gamma / (Z alpha); n_inside defaults to n_points / 3."""
        if n_inside is None:
            n_inside = n_points // 3
        r_cavity = cavity_factor * relativistic_gamma(zalpha) / zalpha
        points = break_points(r_nucleus, r_cavity, n_inside, n_points)
        return cls(knot_sequence(points, order), order, n_gauss)

    @property
    def degree(self):
        return self.order - 1

    @property
    def n_splines(self):
        return self.knots.size - self.order

    @property
    def r_cavity(self):
        return self.knots[-1]
