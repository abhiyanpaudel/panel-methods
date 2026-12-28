from dataclasses import dataclass
from numbers import Integral, Real

import numpy as np
from numpy.typing import NDArray

Array = NDArray[np.float64]


@dataclass(frozen=True)
class Airfoil:
    code: str
    chord: float
    upper: Array
    lower: Array
    camber: Array
    half_thickness: Array

    @property
    def coordinates(self) -> Array:
        """Counterclockwise from the trailing edge."""
        return np.vstack((self.upper[::-1], self.lower[1:]))

    @property
    def nodes(self) -> Array:
        """Clockwise from the trailing edge."""
        return self.coordinates[::-1]


def _positive(value: float, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, Real) or not np.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be positive and finite")
    return float(value)


def naca4(code: str, panels: int = 60, chord: float = 1.0) -> Airfoil:
    if not isinstance(code, str) or len(code) != 4 or not code.isascii() or not code.isdigit():
        raise ValueError('Use four digits such as "0012" or "2412"')
    if not isinstance(panels, Integral) or panels < 4 or panels % 2:
        raise ValueError("panels must be an even integer of at least 4")
    chord = _positive(chord, "chord")

    m = int(code[0]) / 100
    p = int(code[1]) / 10
    t = int(code[2:]) / 100
    if (m == 0) != (p == 0) or t == 0:
        raise ValueError("Use 00 for zero camber, a nonzero position for camber and positive thickness")

    theta = np.linspace(0, np.pi, int(panels) // 2 + 1)
    x = (1 - np.cos(theta)) / 2  # x/c

    scale = m / np.where(x < p, p, 1 - p) ** 2
    yc = m - scale * (x - p) ** 2
    dydx = 2 * scale * (p - x)
    beta = np.arctan(dydx)

    yt = 5 * t * (
        0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2
        + 0.2843 * x**3 - 0.1036 * x**4
    )
    yc[[0, -1]] = yt[[0, -1]] = 0.0

    x, yc, yt = chord * x, chord * yc, chord * yt
    dx = yt * np.sin(beta)
    dy = yt * np.cos(beta)
    upper = np.column_stack((x - dx, yc + dy))
    lower = np.column_stack((x + dx, yc - dy))
    return Airfoil(code, chord, upper, lower, np.column_stack((x, yc)), yt)
