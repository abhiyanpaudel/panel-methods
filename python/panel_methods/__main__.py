"""Run with python -m panel_methods --help."""

import argparse
from pathlib import Path

import numpy as np

from . import linear_vortex, naca4, source_vortex


def main():
    parser = argparse.ArgumentParser(description="Generate a NACA section or compare lifting methods.")
    parser.add_argument("code", help="Four digits including leading zeros, e.g. 0012")
    parser.add_argument("--chord", type=float, default=1.0)
    parser.add_argument("--panels", type=int, help="Even total count, default 60 for geometry or 200 for flow")
    parser.add_argument("--alpha", type=float, help="Supply incidence in degrees to solve both lifting methods")
    parser.add_argument("--csv", type=Path, help="Write coordinates or panel pressure data")
    parser.add_argument("--plot", type=Path, help="Save a figure, e.g. comparison.png")
    args = parser.parse_args()
    count = args.panels if args.panels is not None else (60 if args.alpha is None else 200)
    try:
        foil = naca4(args.code, panels=count, chord=args.chord)
    except ValueError as exc:
        parser.error(str(exc))

    if args.alpha is None:
        data, header = foil.coordinates, "x,y"
        print(f"NACA {foil.code}   chord {foil.chord:g}   {count} panels   {len(data)} nodes")
        if args.plot:
            from .visualization import plot_geometry
            fig = plot_geometry(foil)
    else:
        if not np.isfinite(args.alpha):
            parser.error("--alpha must be finite")
        linear = linear_vortex(foil, args.alpha)
        mixed = source_vortex(foil, args.alpha)
        print(f"NACA {foil.code}   alpha {args.alpha:g} deg   {count} panels")
        print(f"Linear vortex   Cl = {linear.cl:.8f}")
        print(f"Source + vortex Cl = {mixed.cl:.8f}")
        print(f"Absolute gap       = {abs(mixed.cl-linear.cl):.8f}")
        data = np.column_stack((linear.midpoints / foil.chord, linear.cp, mixed.cp, mixed.cp-linear.cp))
        header = "x_over_c,y_over_c,cp_linear,cp_mixed,cp_mixed_minus_linear"
        if args.plot:
            from .visualization import plot_comparison
            fig = plot_comparison(foil, linear, mixed)
    if args.csv:
        np.savetxt(args.csv, data, delimiter=",", header=header, comments="", fmt="%.16g")
    if args.plot:
        fig.savefig(args.plot, dpi=160)


if __name__ == "__main__":
    main()
