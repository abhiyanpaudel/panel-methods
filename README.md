# Panel Methods
Includes source panel method, vortex panel method and the combination of source and vortex. The documents with full mathematical formulation of these methods are also uploaded along with the codes. The code for generating NACA 4 digit airfoil is also included. These codes are for educational purposes. 

- [MATLAB](matlab/) contains the original scripts, formulation PDFs and vortex lattice examples.
- [Python](python/) contains the [solver package](python/panel_methods/), [notebook](python/notebooks/airfoil.ipynb) and [tests](python/tests/).

## Python · two-dimensional methods

The [worked notebook](python/notebooks/airfoil.ipynb) starts with NACA 2212 at 3°.
It compares surface pressure, integrated lift and the effect of refining the
mesh. Its last cell has controls for the airfoil, angle and panel count.

### Run locally

Use Python 3.10 or newer. From the repository root on macOS or Linux, run

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[notebook]"
jupyter lab python/notebooks/airfoil.ipynb
```

For just the solvers and CSV output, install with `python -m pip install -e .`.
Use `python -m pip install -e ".[plot]"` to include Matplotlib without Jupyter.

```sh
python -m panel_methods 0012 --chord 2 --csv coordinates.csv --plot section.png
python -m panel_methods 2212 --alpha 3 --panels 200 --csv pressure.csv --plot comparison.png
```

Without `--alpha`, the command writes dimensional coordinates in the generator's
upper-first order. With `--alpha`, it writes panel midpoints divided by chord,
both pressure coefficients and their difference (mixed minus linear).

### Use the solvers

```python
from panel_methods import naca4, linear_vortex, source_vortex

foil = naca4("2212", panels=200)
for solve in (linear_vortex, source_vortex):
    result = solve(foil, alpha_deg=3)
    print(result.method, round(result.cl, 8))
```

The reference case gives 0.58678232 for linear vortex and 0.58626975 for source + vortex.

| Python entry point | MATLAB reference | Convention |
|---|---|---|
| [`naca4`](python/panel_methods/geometry.py) | [Four-digit generator](matlab/naca_4_digit_airfoil_generator.m) | Cosine spacing, closed trailing edge, 60 panels by default |
| `source_cylinder` | [Cylinder](matlab/source_panel_method/source_panel_method_cylinder.m) | 125 panels, first midpoint upstream |
| `source_panel` | [Symmetric section](matlab/source_panel_method/source_panel_method_symmetric_airfoil.m) | Zero incidence, no circulation |
| `linear_vortex` | [Linear sheet](matlab/vortex_panel_method/vortex_panel.m) | One strength per node, separate trailing-edge values |
| `source_vortex` | [Mixed sheet](matlab/source_vortex_combination/source_vortex_combination.m) | One source per panel and one shared vortex strength |

The [Python solvers](python/panel_methods/solvers.py) visit the lower surface first.
Each result includes the system matrix, right-hand side, strengths, midpoint
coordinates, signed tangential speed in freestream units and pressure coefficients.
The code uses the signed panel angle from the corrected mixed solver for all
constant panels. The PDF retains the earlier formula in Eq. (2.18).

Both lifting methods integrate pressure using the clockwise contour.
The Python implementation divides the resultant by chord, so changing chord
preserves the force coefficients. The original linear vortex script assumes
unit chord for its force sum. The mixed MATLAB script ends at pressure.

These are steady, incompressible, inviscid models. The computed pressure drag
is a numerical diagnostic. The models cannot predict viscous drag or stall.
The [three-dimensional vortex lattice examples](matlab/vortex_lattice_method/) remain in MATLAB.

### Reproduce the checks

```sh
python -m unittest discover -s python/tests -v
```

The NumPy tests cover the generator, symmetry, Kutta conditions, chord scaling,
direct quadrature of panel influences, cylinder pressure and reference airfoil values.
With `octave-cli` and a graphics toolkit available, the test suite also runs
the original scripts with hidden figures and compares every sampled coordinate
or panel value. Otherwise the three Octave tests are skipped.
