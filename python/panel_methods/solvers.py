"""Steady, incompressible, inviscid panel methods with unit freestream speed."""

from dataclasses import dataclass
from numbers import Integral, Real

import numpy as np

from .geometry import Airfoil, Array, _positive


@dataclass(frozen=True)
class Solution:
    """Panel midpoints, surface quantities and the solved linear system.

    vt is signed along the clockwise panel tangent in freestream units.
    For linear vortices, strengths are the n+1 nodal values g from vortex_panel.m.
    For constant sources, strengths are the n source densities. The mixed method
    appends one common vortex density. cd_pressure measures numerical pressure drag.
    """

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
    """Clockwise panels with the fluid on the left. Rows i receive from columns j."""

    def __init__(self, nodes: Array, reference: float, alpha_deg: float):
        if not isinstance(alpha_deg, Real) or not np.isfinite(alpha_deg):
            raise ValueError("alpha_deg must be finite")
        self.alpha = np.deg2rad(alpha_deg)
        self.reference = reference
        self.mid = (nodes[:-1] + nodes[1:]) / 2
        self.dx, self.dy = np.diff(nodes, axis=0).T
        self.length = np.hypot(self.dx, self.dy)
        self.phi = np.arctan2(self.dy, self.dx)
        self.rhs = np.sin(self.phi - self.alpha)
        self.free = np.cos(self.phi - self.alpha)

        # Displacement from the start of j to the control point of i.
        x, y = (self.mid[:, None, :] - nodes[None, :-1, :]).transpose(2, 0, 1)
        self.x, self.y = x, y
        u, v = self.dx / self.length, self.dy / self.length
        self.A = -x*u - y*v
        self.h = y*u - x*v
        delta = self.phi[:, None] - self.phi
        self.C, self.D = np.sin(delta), np.cos(delta)
        # Signed angle and log-distance ratio from source_vortex_combination.m.
        # Self coefficients are replaced by their exterior limits below.
        B = x*x + y*y
        self.H = np.arctan2(self.length * self.h, B + self.A * self.length)
        self.L = np.log(np.hypot(x - self.dx, y - self.dy) / np.sqrt(B))

    def solution(self, name, matrix, rhs, strengths, vt):
        cp = 1 - vt**2
        # Integrate -Cp n ds and divide by chord (diameter for a cylinder).
        cx = cp @ self.dy / self.reference
        cy = -cp @ self.dx / self.reference
        c, s = np.cos(self.alpha), np.sin(self.alpha)
        return Solution(name, float(np.rad2deg(self.alpha)), self.mid, vt, cp,
                        float(cy*c - cx*s), float(cx*c + cy*s), strengths, matrix, rhs)


def _constant_panels(p: _Panels, *, lifting: bool) -> Solution:
    """Constant sources, optionally with one shared vortex-sheet density."""
    normal = p.C * p.L + p.D * p.H      # I(i,j)
    tangent = p.C * p.H - p.D * p.L     # J(i,j)
    np.fill_diagonal(normal, np.pi)
    np.fill_diagonal(tangent, 0.0)
    rhs = 2 * np.pi * p.rhs
    if lifting:
        # Bn = J and Bt = -I. The final column sums the vortex contributions.
        matrix = np.column_stack((normal, tangent.sum(axis=1)))
        tangent = np.column_stack((tangent, -normal.sum(axis=1)))
        # Opposite panel directions at the trailing edge give V1 + Vn = 0.
        matrix = np.vstack((matrix, tangent[0] + tangent[-1]))
        rhs = np.append(rhs, -2 * np.pi * (p.free[0] + p.free[-1]))
    else:
        matrix = normal
    strengths = np.linalg.solve(matrix, rhs)
    vt = p.free + tangent @ strengths / (2 * np.pi)
    return p.solution("mixed" if lifting else "source", matrix, rhs, strengths, vt)


def source_panel(foil: Airfoil) -> Solution:
    """Source-only benchmark for a symmetric section at zero incidence."""
    if not foil.code.startswith("00"):
        raise ValueError("Use a symmetric 00xx section for the source-only benchmark")
    return _constant_panels(_Panels(foil.nodes, foil.chord, 0.0), lifting=False)


def source_cylinder(panels: int = 125, radius: float = 1.0) -> Solution:
    """Uniform cylinder panels, first midpoint upstream as in the MATLAB example."""
    if not isinstance(panels, Integral) or panels < 3:
        raise ValueError("panels must be an integer of at least 3")
    radius = _positive(radius, "radius")
    theta = np.pi - (2 * np.arange(panels + 1) - 1) * np.pi / panels
    nodes = radius * np.column_stack((np.cos(theta), np.sin(theta)))
    nodes[-1] = nodes[0]
    return _constant_panels(_Panels(nodes, 2 * radius, 0.0), lifting=False)


def source_vortex(foil: Airfoil, alpha_deg: float = 0.0) -> Solution:
    """Solve the combined source and vortex system in source_vortex_combination.m."""
    return _constant_panels(_Panels(foil.nodes, foil.chord, alpha_deg), lifting=True)


def linear_vortex(foil: Airfoil, alpha_deg: float = 0.0) -> Solution:
    """Linear vortex sheet with independent endpoint strengths at the trailing edge."""
    p = _Panels(foil.nodes, foil.chord, alpha_deg)
    # The linear vortex script uses the opposite signed normal distance.
    A, C, D, E, F, G = p.A, p.C, p.D, -p.h, 2 * p.L, -p.H
    angle = p.phi[:, None] - 2 * p.phi
    P = p.x * np.sin(angle) + p.y * np.cos(angle)
    Q = p.x * np.cos(angle) - p.y * np.sin(angle)
    cn2 = D + (0.5 * Q * F - (A*C + D*E) * G) / p.length
    cn1 = 0.5 * D * F + C * G - cn2
    ct2 = C + (0.5 * P * F + (A*D - C*E) * G) / p.length
    ct1 = 0.5 * C * F - D * G - ct2
    np.fill_diagonal(cn1, -1.0)
    np.fill_diagonal(cn2, 1.0)
    np.fill_diagonal(ct1, np.pi / 2)
    np.fill_diagonal(ct2, np.pi / 2)

    # Node j receives the end of panel j-1 and the start of panel j.
    n = len(p.length)
    an = np.zeros((n + 1, n + 1))
    at = np.zeros((n, n + 1))
    an[:-1, :-1] = cn1
    an[:-1, 1:] += cn2
    at[:, :-1] = ct1
    at[:, 1:] += ct2
    an[-1, [0, -1]] = 1.0  # Kutta condition on the two endpoint strengths
    rhs = np.append(p.rhs, 0.0)
    g = np.linalg.solve(an, rhs)
    return p.solution("linear", an, rhs, g, p.free + at @ g)
