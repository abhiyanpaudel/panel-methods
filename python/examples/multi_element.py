import argparse
from pathlib import Path

import numpy as np

from panel_methods import multi_element


def main():
    parser = argparse.ArgumentParser(description="Coupled linear vortex panels")
    parser.add_argument("section", choices=("30p30n", "clark-y"), nargs="?", default="30p30n")
    parser.add_argument("--alpha", type=float, help="angle of attack in degrees")
    parser.add_argument("--panel", type=int, help="inducing panel, numbered from 1")
    parser.add_argument("--probe", type=int, help="control point, numbered from 1")
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    angle, i, j = (21.34, 561, 917) if args.section == "30p30n" else (6, 220, 340)
    if args.alpha is not None:
        angle = args.alpha

    folder = Path(__file__).resolve().parents[2] / "coordinates" / args.section
    names = ("slat", "main", "flap")
    xy = [np.loadtxt(folder / f"{name}.dat") for name in names]
    i = args.probe if args.probe is not None else i
    j = args.panel if args.panel is not None else j
    n = sum(len(pts)-1 for pts in xy)
    if not (1 <= i <= n and 1 <= j <= n):
        parser.error(f"Panel and probe must be in the range 1 to {n}")
    sol = multi_element(xy, angle)
    print(f"{args.section} at {angle:g} degrees")
    for name, cl in zip(names, sol.cl_elements):
        print(f"{name:5s} {cl:10.6f}")
    print(f"Total {sol.cl:10.6f}")
    print(f"Panel {j} at probe {i}: vn/U = {sol.normal[i-1,j-1]:.8f}, "
          f"vt/U = {sol.tangent[i-1,j-1]:.8f}")

    if args.plot:
        import matplotlib.pyplot as plt

        from panel_methods.visualization import plot_multi_element

        plot_multi_element(xy, sol, i-1, j-1)
        plt.show()


if __name__ == "__main__":
    main()
