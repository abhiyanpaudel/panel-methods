# Panel Methods

This repository contains implementations of the source panel, vortex panel, combined source–vortex and vortex lattice methods, along with a NACA 4-digit airfoil generator. The mathematical formulations are included alongside the implementations.

- [MATLAB](matlab/) — Original implementations.
- [Python](python/) — Python implementations and tests.
- [Notes](notes/) — Mathematical formulations and derivations.
- [Notebooks](notebooks/) — Interactive numerical examples.

| Method | Notes | MATLAB | Python |
|---|---|---|---|
| NACA 4-digit airfoil | — | [Generator](matlab/naca_4_digit_airfoil_generator.m) | [`naca4`](python/panel_methods/geometry.py#L36) |
| Source panels | [PDF](notes/source_panel_method.pdf) | [Cylinder](matlab/source_panel_method/source_panel_method_cylinder.m) · [Symmetric airfoil](matlab/source_panel_method/source_panel_method_symmetric_airfoil.m) | [`source_cylinder`](python/panel_methods/solvers.py#L95) · [`source_panel`](python/panel_methods/solvers.py#L89) |
| Linear vortex panels | [PDF](notes/vortex_panel_method.pdf) | [Airfoil](matlab/vortex_panel_method/vortex_panel.m) | [`linear_vortex`](python/panel_methods/solvers.py#L109) |
| Multi-element airfoils | [Notes](notes/multi_element.md) · [Coordinates](coordinates/) | [Slat, main and flap](matlab/vortex_panel_method/airfoil_elements.m) | [`multi_element`](python/panel_methods/solvers.py#L152) · [Example](python/examples/multi_element.py) |
| Source + vortex panels | [PDF](notes/source_vortex_combination.pdf) | [Airfoil](matlab/source_vortex_combination/source_vortex_combination.m) | [`source_vortex`](python/panel_methods/solvers.py#L105) |
| Vortex lattice | [PDF](notes/vortex_lattice_method.pdf) | [Swept wing](matlab/vortex_lattice_method/) | [`swept_wing`](python/vortex_lattice_method/vlm.py) |

The [source + vortex code](matlab/source_vortex_combination/source_vortex_combination.m#L75-L79) uses signed height in place of $\sqrt{B-A^2}$ in Eq. (2.18).
Use unit chord when comparing lift with the MATLAB linear vortex script.

## Python 3.10+

The [NACA 2212 notebook](notebooks/airfoil.ipynb) compares pressure and lift at $3^\circ$ as the panel count changes.

```sh
python -m pip install -e ".[notebook]"
jupyter lab notebooks/airfoil.ipynb
```

`python -m vortex_lattice_method` runs Figures 9 and 10 at 2°. Induced drag is a [Trefftz-plane estimate](https://mediatum.ub.tum.de/doc/1297578/1297578.pdf#page=50) added in Python.

Run the tests with `python -m unittest discover -s python/tests`.

## Use and attribution

These examples are intended for education and numerical experimentation. The [MIT License](LICENSE) covers the original code, including notebook code cells. Original notebook text and illustrations by Abhiyan Paudel are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The legacy PDFs in [notes](notes/) are excluded from both licenses. Third-party material retains its original terms.
