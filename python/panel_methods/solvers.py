from dataclasses import dataclass
from numbers import Integral, Real
from typing import Sequence

import numpy as np

from .geometry import Airfoil, Array, _positive


@dataclass(frozen=True)
class Solution:
    method: str
    alpha_deg: float
    midpoints: Array
    vt: Array
    cp: Array
    cl: float
    cd_pressure: float
    strengths: Array
    matrix: Array
    rhs: Array


class _Panels:
    def __init__(self, nodes: Array, reference: float, alpha_deg: float,
                 starts: np.ndarray | None = None):
        if not isinstance(alpha_deg, Real) or not np.isfinite(alpha_deg):
            raise ValueError("alpha_deg must be finite")
        self.alpha = np.deg2rad(alpha_deg)
        self.reference = reference
        if starts is None:
            starts = np.arange(len(nodes) - 1)
        first, last = nodes[starts], nodes[starts + 1]
        self.mid = (first + last) / 2
        self.dx, self.dy = (last - first).T
        self.Sj = np.hypot(self.dx, self.dy)
        self.phi = np.arctan2(self.dy, self.dx)
        self.rhs = np.sin(self.phi - self.alpha)
        self.free = np.cos(self.phi - self.alpha)

        # control point i, panel j
        xa, ya = first.T
        xmid, ymid = self.mid.T
        x = xmid[:, None] - xa
        y = ymid[:, None] - ya
        self.x, self.y = x, y
        u, v = self.dx / self.Sj, self.dy / self.Sj
        self.A = -x*u - y*v
        B = x*x + y*y
        delta = self.phi[:, None] - self.phi
        self.C, self.D = np.sin(delta), np.cos(delta)
        self.h = y*u - x*v  # signed height in place of sqrt(B - A**2)
        self.H = np.arctan2(self.Sj * self.h, B + self.A * self.Sj)
        self.L = np.log(np.hypot(x - self.dx, y - self.dy) / np.sqrt(B))

    def solution(self, name, matrix, rhs, strengths, vt):
        cp = 1 - vt**2
        cx = cp @ self.dy / self.reference
        cy = -cp @ self.dx / self.reference
        c, s = np.cos(self.alpha), np.sin(self.alpha)
        cl = cy*c - cx*s
        cd = cx*c + cy*s
        return Solution(name, float(np.rad2deg(self.alpha)), self.mid, vt, cp,
                        float(cl), float(cd), strengths, matrix, rhs)


def _constant_panels(p: _Panels, *, lifting: bool) -> Solution:
    I = p.C * p.L + p.D * p.H
    J = p.C * p.H - p.D * p.L
    np.fill_diagonal(I, np.pi)
    np.fill_diagonal(J, 0.0)

    P = I
    Q = 2 * np.pi * p.rhs
    if lifting:
        # Bn = J, Bt = -I
        P = np.column_stack((I, J.sum(axis=1)))
        J = np.column_stack((J, -I.sum(axis=1)))

        # Kutta condition
        P = np.vstack((P, J[0] + J[-1]))
        Q = np.append(Q, -2 * np.pi * (p.free[0] + p.free[-1]))

    lamda = np.linalg.solve(P, Q)
    v = p.free + J @ lamda / (2 * np.pi)
    return p.solution("mixed" if lifting else "source", P, Q, lamda, v)


def source_panel(foil: Airfoil) -> Solution:
    if not foil.code.startswith("00"):
        raise ValueError("Use a symmetric 00xx section for the source-only benchmark")
    return _constant_panels(_Panels(foil.nodes, foil.chord, 0.0), lifting=False)


def source_cylinder(panels: int = 125, radius: float = 1.0) -> Solution:
    if not isinstance(panels, Integral) or panels < 3:
        raise ValueError("panels must be an integer of at least 3")
    radius = _positive(radius, "radius")
    theta = np.pi - (2 * np.arange(panels + 1) - 1) * np.pi / panels
    nodes = radius * np.column_stack((np.cos(theta), np.sin(theta)))
    nodes[-1] = nodes[0]
    return _constant_panels(_Panels(nodes, 2 * radius, 0.0), lifting=False)


def source_vortex(foil: Airfoil, alpha_deg: float = 0.0) -> Solution:
    return _constant_panels(_Panels(foil.nodes, foil.chord, alpha_deg), lifting=True)


def linear_vortex(foil: Airfoil, alpha_deg: float = 0.0) -> Solution:
    p = _Panels(foil.nodes, foil.chord, alpha_deg)
    cn1, cn2, ct1, ct2 = _vortex_coefficients(p)
    n = len(p.Sj)
    an = np.zeros((n + 1, n + 1))
    at = np.zeros((n, n + 1))
    an[:-1, :-1] = cn1
    an[:-1, 1:] += cn2
    at[:, :-1] = ct1
    at[:, 1:] += ct2
    an[-1, [0, -1]] = 1.0
    rhs = np.append(p.rhs, 0.0)
    g = np.linalg.solve(an, rhs)
    return p.solution("linear", an, rhs, g, p.free + at @ g)


def _vortex_coefficients(p):
    Sj = p.Sj
    A, C, D = p.A, p.C, p.D
    E, F, G = -p.h, 2 * p.L, -p.H
    angle = p.phi[:, None] - 2 * p.phi
    P = p.x * np.sin(angle) + p.y * np.cos(angle)
    Q = p.x * np.cos(angle) - p.y * np.sin(angle)
    cn2 = D + (0.5 * Q * F - (A*C + D*E) * G) / Sj
    cn1 = 0.5 * D * F + C * G - cn2
    ct2 = C + (0.5 * P * F + (A*D - C*E) * G) / Sj
    ct1 = 0.5 * C * F - D * G - ct2
    np.fill_diagonal(cn1, -1.0)
    np.fill_diagonal(cn2, 1.0)
    np.fill_diagonal(ct1, np.pi / 2)
    np.fill_diagonal(ct2, np.pi / 2)

    return cn1, cn2, ct1, ct2


@dataclass(frozen=True)
class MultiElementSolution(Solution):
    cl_elements: Array
    starts: np.ndarray
    normal: Array
    tangent: Array


def multi_element(contours: Sequence[Array], alpha_deg: float = 0.0,
                  reference: float = 1.0) -> MultiElementSolution:
    """Clockwise contours, each starting and ending at its own sharp trailing edge."""
    reference = _positive(reference, "reference")
    loops = [np.asarray(xy, dtype=float) for xy in contours]
    if not loops:
        raise ValueError("At least one contour is required")
    for xy in loops:
        if xy.ndim != 2 or xy.shape[1] != 2 or len(xy) < 4 or not np.isfinite(xy).all():
            raise ValueError("Use finite (x, y) coordinates for each contour")
        if not np.array_equal(xy[0], xy[-1]):
            raise ValueError("Close each contour at the trailing edge")
        x, y = xy.T
        if np.any(np.hypot(np.diff(x), np.diff(y)) == 0):
            raise ValueError("Zero-length panel")
        if x[:-1] @ y[1:] >= y[:-1] @ x[1:]:
            raise ValueError("Order the nodes clockwise")

    m = len(loops)
    offsets = np.cumsum([0] + [len(xy) for xy in loops])
    first, last = offsets[:-1], offsets[1:] - 1
    starts = np.delete(np.arange(offsets[-1]), last)
    p = _Panels(np.vstack(loops), reference, alpha_deg, starts)
    cn1, cn2, ct1, ct2 = _vortex_coefficients(p)
    n = len(starts)
    an = np.zeros((n + m, n + m))
    at = np.zeros((n, n + m))
    an[:n, starts] = cn1
    an[:n, starts + 1] += cn2
    at[:, starts] = ct1
    at[:, starts + 1] += ct2

    # One Kutta equation per element.
    rows = n + np.arange(m)
    an[rows, first] = an[rows, last] = 1
    rhs = np.r_[p.rhs, np.zeros(m)]
    g = np.linalg.solve(an, rhs)
    sol = p.solution("multi_element", an, rhs, g, p.free + at @ g)
    dl = -sol.cp * (p.dx*np.cos(p.alpha) + p.dy*np.sin(p.alpha)) / reference
    cl = np.add.reduceat(dl, first - np.arange(m))

    # Keep panel j separate from its neighbours at the two shared nodes.
    normal = cn1*g[starts] + cn2*g[starts + 1]
    tangent = ct1*g[starts] + ct2*g[starts + 1]
    return MultiElementSolution(**vars(sol), cl_elements=cl, starts=starts,
                                normal=normal, tangent=tangent)
