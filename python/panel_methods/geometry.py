"""NACA four-digit coordinates following naca_4_digit_airfoil_generator.m."""

from dataclasses import dataclass
from numbers import Integral, Real

import numpy as np
from numpy.typing import NDArray

Array = NDArray[np.float64]


@dataclass(frozen=True)
class Airfoil:
    """Dimensional surface and mean-line coordinates, each running nose to tail."""

    code: str
    chord: float
    upper: Array
    lower: Array
    camber: Array
    half_thickness: Array

    @property
    def coordinates(self) -> Array:
        """Closed, upper-first loop from the trailing edge, as in the generator."""
        return np.vstack((self.upper[::-1], self.lower[1:]))

    @property
    def nodes(self) -> Array:
        """Clockwise loop from the trailing edge, as in the panel solvers."""
        return self.coordinates[::-1]


def _positive(value: float, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, Real) or not np.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be positive and finite")
    return float(value)


def naca4(code: str, panels: int = 60, chord: float = 1.0) -> Airfoil:
    """Generate a closed-edge NACA section on cosine-spaced chord stations.

    Pass the designation as a string to preserve leading zeros, e.g. "0012".
    'panels' counts both surfaces together. The closed loop has panels + 1 rows.
    """
    if not isinstance(code, str) or len(code) != 4 or not code.isascii() or not code.isdigit():
        raise ValueError('Use four digits such as "0012" or "2412"')
    if not isinstance(panels, Integral) or panels < 4 or panels % 2:
        raise ValueError("panels must be an even integer of at least 4")
    chord = _positive(chord, "chord")
    m, p, t = int(code[0]) / 100, int(code[1]) / 10, int(code[2:]) / 100
    if (m == 0) != (p == 0) or t == 0:
        raise ValueError("Use 00 for zero camber, a nonzero position for camber and positive thickness")

    theta = np.linspace(0, np.pi, int(panels) // 2 + 1)
    x = (1 - np.cos(theta)) / 2  # x/c
    # Choose the denominator first so symmetric sections never divide by p = 0.
    scale = m / np.where(x < p, p, 1 - p) ** 2
    yc = m - scale * (x - p) ** 2
    slope = 2 * scale * (p - x)
    # The -0.1036 coefficient closes the trailing edge in the MATLAB scripts.
    yt = 5 * t * (
        0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2
        + 0.2843 * x**3 - 0.1036 * x**4
    )
    yc[[0, -1]] = yt[[0, -1]] = 0.0
    camber = chord * np.column_stack((x, yc))
    beta = np.arctan(slope)
    offset = (chord * yt)[:, None] * np.column_stack((-np.sin(beta), np.cos(beta)))
    return Airfoil(code, chord, camber + offset, camber - offset, camber, chord * yt)
