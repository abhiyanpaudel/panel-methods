from dataclasses import dataclass
from numbers import Integral, Real

import numpy as np


@dataclass(frozen=True)
class Wing:
    cl: float
    cdi: float
    y: np.ndarray
    gamma: np.ndarray
    section_cl: np.ndarray
    downwash: np.ndarray
    g: np.ndarray
    w: np.ndarray
    rhs: np.ndarray
    xctrl_rt: np.ndarray
    yctrl_rt: np.ndarray


def _horseshoe(x, y, x1, y1, x2, y2):
    a, b = x[:, None] - x1, y[:, None] - y1
    c, d = x[:, None] - x2, y[:, None] - y2
    r1, r2 = np.hypot(a, b), np.hypot(c, d)
    cross = a*d - b*c
    dot = a*c + b*d

    # Equivalent forms on opposite sides of a right angle.
    bound = np.empty_like(cross)
    np.divide(cross * (1/r1 + 1/r2), r1*r2 + dot, out=bound, where=dot >= 0)
    np.divide((r1*r2 - dot) * (1/r1 + 1/r2), cross, out=bound, where=dot < 0)
    return (bound - (1 + a/r1)/b + (1 + c/r2)/d) / (4*np.pi)


def _trefftz(gamma, dy):
    # Far-wake downwash, positive down. Extension to the MATLAB lift calculation.
    edges = -np.diff(gamma, prepend=0., append=0.)
    j = np.arange(len(gamma)) + 0.5
    r = dy * (j[:, None] - np.arange(len(edges)))
    return -(1/r) @ edges / (2*np.pi)


def swept_wing(alpha_deg=2., N=4, M=1, *, U=1., b=1., ar=5., sweep_deg=45.):
    """N panels per half-span, M along the chord. M = 1 for spanwise panels only."""
    if any(isinstance(i, bool) or not isinstance(i, Integral) or i < 1 for i in (N, M)):
        raise ValueError("N and M must be positive integers")
    if not all(isinstance(v, Real) and np.isfinite(v) for v in (alpha_deg, U, b, ar, sweep_deg)):
        raise ValueError("Wing parameters must be finite")
    if min(U, b, ar) <= 0 or abs(sweep_deg) >= 90:
        raise ValueError("Use positive U, span and aspect ratio, with |sweep| < 90 degrees")

    c = b/ar
    dx, dy = c/M, 0.5*b/N
    alpha = np.deg2rad(alpha_deg)
    slope = np.tan(np.deg2rad(sweep_deg))

    i, j = np.indices((M, N)).reshape(2, -1)
    y1, y2 = j*dy, (j + 1)*dy
    x1 = (i + 0.25)*dx + slope*y1
    x2 = (i + 0.25)*dx + slope*y2
    xctrl_rt = (x1 + x2 + dx)/2
    yctrl_rt = (y1 + y2)/2

    w_s = _horseshoe(xctrl_rt, yctrl_rt, x1, y1, x2, y2)
    w_p = _horseshoe(xctrl_rt, yctrl_rt, x2, -y2, x1, -y1)
    w = w_s + w_p
    rhs = np.full(N*M, -U*np.sin(alpha))
    g = np.linalg.solve(w, rhs)

    y = (np.arange(2*N) + 0.5 - N)*dy
    gamma_rt = g.reshape(M, N).sum(axis=0)
    gamma = np.r_[gamma_rt[::-1], gamma_rt]
    section_cl = 2*gamma/(U*c)
    cl = section_cl.sum()*dy/b
    downwash = _trefftz(gamma, dy)
    cdi = (gamma @ downwash)*dy/(U**2*b*c)
    return Wing(float(cl), float(cdi), y, gamma, section_cl, downwash,
                g, w, rhs, xctrl_rt, yctrl_rt)
