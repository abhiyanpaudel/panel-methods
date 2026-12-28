"""Matplotlib views for the airfoil generator and lifting methods."""

import matplotlib.pyplot as plt
import numpy as np

from .geometry import Airfoil
from .solvers import Solution

BLUE = "#156087"
AMBER = "#ae4a12"
INK = "#132b40"


def _axes(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#aabfca")
    ax.tick_params(colors="#425c70", length=3)
    ax.grid(axis="y", color="#e0e9ee", lw=0.8)
    ax.set_axisbelow(True)
    ax.margins(x=0.02)


def plot_geometry(foil: Airfoil):
    """Draw dimensional coordinates with equal axis scales."""
    fig, ax = plt.subplots(figsize=(9, 3), layout="constrained")
    _axes(ax)
    x, y = foil.coordinates.T
    ax.fill(x, y, color="#e1f1f7")
    ax.plot(x, y, ".-", color=BLUE, ms=3, lw=1.3, label="Panel nodes")
    ax.plot(*foil.camber.T, "--", color=AMBER, lw=1.7, label="Mean camber line")
    ax.set_aspect("equal", adjustable="datalim")
    ax.set(xlabel="$x$", ylabel="$y$")
    ax.set_title(f"NACA {foil.code}    /    {len(x)-1} panels", loc="left", color=INK)
    ax.legend(loc="upper right", frameon=False, ncols=2, fontsize=9)
    return fig


def plot_comparison(foil: Airfoil, linear: Solution, mixed: Solution):
    """Pressure curves and their pointwise difference on the same panel mesh."""
    mid = (foil.nodes[1:] + foil.nodes[:-1]) / 2
    if (linear.method != "linear" or mixed.method != "mixed"
            or linear.alpha_deg != mixed.alpha_deg
            or any(not np.array_equal(r.midpoints, mid) for r in (linear, mixed))):
        raise ValueError("Provide linear and mixed results for the same foil, mesh and angle")

    x = mid[:, 0] / foil.chord
    half = len(x) // 2
    fig, (ax, diff) = plt.subplots(
        2, 1, figsize=(9, 6), height_ratios=[2, 1], sharex=True, layout="constrained"
    )
    _axes(ax)
    _axes(diff)
    ax.set_title(f"NACA {foil.code}    /    {linear.alpha_deg:g}°    /    {len(x)} panels",
                 color=INK, loc="left", pad=12)
    for result, color, style, name in (
        (linear, BLUE, "-", "Linear vortex"),
        (mixed, AMBER, "--", "Source + vortex"),
    ):
        label = rf"{name}    $C_l = {result.cl:.5f}$"
        ax.plot(x, result.cp, style, color=color, lw=1.8, label=label)
    ax.invert_yaxis()
    ax.set_ylabel(r"Pressure coefficient  $C_p$")
    ax.legend(loc="upper right", frameon=True, edgecolor="none", framealpha=0.94)

    delta = mixed.cp - linear.cp
    diff.axhline(0, color="#8799a3", lw=0.9)
    diff.plot(x[half:], delta[half:], color=INK, lw=1.6, label="Upper surface")
    diff.plot(x[:half], delta[:half], color=INK, ls="--", lw=1.6, label="Lower surface")
    diff.set_title("Source + vortex minus linear vortex", color=INK, fontsize=11,
                   loc="left", pad=12)
    diff.set(xlabel=r"Chord position  $x/c$", ylabel=r"$\Delta C_p$")
    diff.legend(loc="upper right", bbox_to_anchor=(1, 1.29), frameon=False, ncols=2, fontsize=9)
    return fig
