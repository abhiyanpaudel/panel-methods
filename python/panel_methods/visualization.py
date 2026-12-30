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


def plot_multi_element(contours, sol, i, j):
    """Probe i and inducing panel j use zero-based indices."""
    from matplotlib.colors import SymLogNorm

    fig = plt.figure(figsize=(12, 5.4), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 1.45], width_ratios=[1.65, 1])
    shape = fig.add_subplot(grid[0, 0])
    cp = fig.add_subplot(grid[1, 0], sharex=shape)
    matrix = fig.add_subplot(grid[:, 1])
    edges = np.cumsum([0]+[len(p)-1 for p in contours])
    nodes = edges + np.arange(len(edges))
    names = ["Slat", "Main", "Flap"] if len(contours) == 3 else range(1, len(contours)+1)
    for label, pts, a, b in zip(names, contours, edges, edges[1:]):
        shape.plot(*pts.T, color=INK, lw=1)
        cp.plot(sol.midpoints[a:b, 0], sol.cp[a:b], label=label)
    shape.scatter(*sol.midpoints[j], label=f"Panel {j+1}", color=AMBER, s=34, zorder=3)
    shape.scatter(*sol.midpoints[i], label=f"Probe {i+1}", color=BLUE, marker="x", s=45, zorder=4)
    shape.set_aspect("equal", adjustable="datalim")
    shape.set(ylabel="$y/c$")
    shape.set_title(rf"$\alpha={sol.alpha_deg:g}^\circ$    $C_l={sol.cl:.4f}$", loc="left")
    shape.legend(loc="lower left", frameon=False, ncols=2, fontsize=9)
    cp.set(xlabel="$x/c$", ylabel="$C_p$")
    cp.invert_yaxis()
    cp.legend(frameon=False, ncols=len(contours))
    _axes(shape)
    _axes(cp)

    norm = SymLogNorm(linthresh=0.001, vmin=-1, vmax=1)
    image = matrix.imshow(sol.matrix[:edges[-1]], cmap="RdBu_r", norm=norm, interpolation="nearest")
    for row, col in zip(edges[1:-1], nodes[1:-1]):
        matrix.axhline(row-0.5, lw=0.8, color=INK)
        matrix.axvline(col-0.5, lw=0.8, color=INK)
    matrix.axhline(i, color=BLUE, lw=1)
    matrix.axvline(sol.starts[j]+0.5, color=AMBER, lw=1)
    matrix.set_xticks((nodes[:-1]+nodes[1:]-1)/2, names)
    matrix.set_yticks((edges[:-1]+edges[1:]-1)/2, names)
    matrix.set(title="Normal influence", xlabel="Vortex nodes", ylabel="Control points")
    fig.colorbar(image, ax=matrix, orientation="horizontal", shrink=0.9, extend="both", label="$A_n$")
    return fig
