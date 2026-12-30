# Multi-element airfoils: linear vortex panels

How can a flap change the pressure on the main airfoil? A vortex panel on the flap induces velocity on the other elements. The strengths on all three contours must adjust to satisfy the boundary conditions.

The [single-airfoil formulation](vortex_panel_method.pdf) carries over to several closed contours. The changes are in the numbering, the Kutta conditions and the bookkeeping for the forces.

## Coordinates

Each file has two columns, $x/c$ and $y/c$. Follow the nodes clockwise from the trailing edge and return to the same point. Keep both endpoint strengths. There is no panel across a slot.

| Geometry | Reference chord | Slat | Main | Flap |
|---|---|---:|---:|---:|
| [Clark Y](../coordinates/clark-y/) | Main chord | 100 | 180 | 90 |
| [30P-30N](../coordinates/30p30n/) | Stowed chord | 240 | 504 | 256 |

Counts are panels. Each file has one extra row for the last node. These are the resampled solver inputs.

**Clark Y.** The archived MATLAB script **airfoil_new.m** assembled a Clark Y section, a slat cut from its profile and a NACA 23012 flap. The original exports were MainWingClarkY.dat, SlatDimensions.dat and Flap.dat. The main chord was aligned with the $x$ axis, small trailing-edge gaps closed and the contours resampled using cubic splines. The flap here is about 15% of the main chord and is set 20° down about its nose.

**30P-30N.** This McDonnell Douglas configuration has a leading-edge slat and trailing-edge flap, both deflected 30°. The [fourth AIAA High Lift Prediction Workshop](https://aiaa-hlpw.org/HLPW/index-workshop4.html) supplied the 18-inch BANC variant in the auxiliary 30P-30N case, version 1. The input curve file was **2010_30p30n_thik_te_18inches.crv.dat**. Its 11 curves were divided by the stowed chord. The eight surface curves were resampled separately to preserve the cove corners. For each element, both ends were tapered to their midpoint with a cosine weight over 15% of the contour length per end. This makes a sharp trailing edge for the panel model.

## Assemble the system

Take the freestream speed as unity. Let $i$ be the control point, $j$ the inducing panel, $k$ its first node and $g=\gamma/(2\pi U_\infty)$. The sheet strength varies linearly from node $k$ to node $k+1$. The control point is the panel midpoint.

$$
\frac{v_{n,ij}}{U_\infty} = C_{n1,ij}g_k+C_{n2,ij}g_{k+1}
$$

Sum over every panel on every element. For a clockwise contour the outward normal is $(-\sin\phi_i,\cos\phi_i)$. The normal velocity induced by the sheet must cancel the freestream component.

$$
\sum_j \frac{v_{n,ij}}{U_\infty}=\sin(\phi_i-\alpha)
$$

Each coefficient goes into the column of its node. Adjacent panels share a column within one contour. In MATLAB, the two additions are

~~~matlab
an(i,k)   = an(i,k)   + cn1(i,j);
an(i,k+1) = an(i,k+1) + cn2(i,j);
~~~

With $N$ panels on $m$ elements there are $N+m$ unknown strengths. Each sharp trailing edge supplies one Kutta equation, $g_{\mathrm{first}}+g_{\mathrm{last}}=0$. The 30P-30N example has 1,000 normal equations and three Kutta equations. The normal rows of the assembled matrix are grouped by receiving element and the columns by inducing element.

$$
A_n =
\begin{bmatrix}
 A_{ss} & A_{sm} & A_{sf} \\
 A_{ms} & A_{mm} & A_{mf} \\
 A_{fs} & A_{fm} & A_{ff}
\end{bmatrix}
$$

Here $s,m,f$ denote slat, main and flap. The block $A_{mf}$ has 504 rows and 257 columns. It describes how the flap nodes affect the main element. The three Kutta rows are appended below these blocks.

## Follow one panel

At $\alpha=21.34^\circ$, choose flap panel 917 and probe 561 on the main airfoil. In one-based numbering, nodes 919 and 920 belong to panel 917. Each earlier contour added an extra trailing-edge node.

| Contribution from panel 917 alone | Value |
|---|---:|
| $v_{n,ij}/U_\infty$ | +0.00112204 |
| $v_{t,ij}/U_\infty$ | +0.00018602 |

For this pair, the two assembled normal coefficients are 0.004005 and 0.004025. Both entries also include neighboring panels. Use the local endpoint coefficients above to isolate one panel. The total normal velocity at the probe is zero to numerical precision after adding all panel contributions and the freestream.

## Pressure and lift

$$
\frac{V_{t,i}}{U_\infty}=\cos(\phi_i-\alpha)+\sum_j \frac{v_{t,ij}}{U_\infty},
\qquad C_{p,i}=1-\left(\frac{V_{t,i}}{U_\infty}\right)^2
$$

Integrate the pressure on each element $b$ with the same reference chord $c$. The signed area in the pressure plot gives the chord-normal component. Lift also includes the projection of the axial force.

$$
C_{l,b}=-\sum_{i\in b} C_{p,i}
\frac{\Delta x_i\cos\alpha+\Delta y_i\sin\alpha}{c},
\qquad C_l=\sum_b C_{l,b}
$$

| Potential flow | Slat | Main | Flap | Total |
|---|---:|---:|---:|---:|
| Clark Y at 6° | 0.28036 | 1.65030 | 0.20592 | 2.13658 |
| 30P-30N at 21.34° | 1.03026 | 3.84108 | 0.46925 | 5.34060 |

## Why does the main element carry more lift?

Deflecting the flap down increases the effective camber of the assembly. The flap circulation induces upwash at the main trailing edge. To keep the flow leaving that edge smoothly, the main element takes on more circulation. Compare the upper and lower surface pressures on the same main contour before and after the change.

At $6^\circ$ on the Clark Y assembly, remove the flap and solve again. The total falls to $C_l=1.15877$. Of the increase when the $20^\circ$ flap is added, 78.94% appears on the main element and slat together. A flap at zero deflection still induces velocity. Starting with that flap installed gives a different baseline and a different share.

## Where does the model stop?

In real flow the main-element wake can recover pressure above the flap, and a new boundary layer starts on the flap. As deflection increases, the flow may separate under the adverse pressure gradient. The panel method resolves the mutual induction and pressure loading but has no boundary-layer model. Use tunnel data to study maximum lift and stall.

For 30P-30N, NASA Langley measured a total of 4.2780 at 21.34° and 4.1695 at 23.28°. The model gives 5.3406 and 5.5483. This steady, incompressible, inviscid calculation cannot predict viscous separation or stall. The original 22-inch tunnel model had a thinner slat trailing edge. The comparison is qualitative. Pressure peaks near sharp corners are sensitive to panel spacing.

## Run the calculation

In MATLAB run [airfoil_elements.m](../matlab/vortex_panel_method/airfoil_elements.m). Change the section at the top to switch geometries. The solver is [multi_element.m](../matlab/vortex_panel_method/multi_element.m).

From the repository root, run the [Python example](../python/examples/multi_element.py) with the plotting dependencies installed.

~~~sh
python -m pip install -e ".[plot]"
python python/examples/multi_element.py 30p30n --panel 917 --probe 561 --plot
python python/examples/multi_element.py clark-y --alpha 6 --plot
~~~

The command line and MATLAB use one-based numbers. Python arrays start at zero. The first example reads the normal velocity contribution from `sol.normal[560, 916]`. At fixed geometry the influence coefficients stay constant as the angle of attack changes.

## References

- A. Paudel, [Vortex Panel Method](vortex_panel_method.pdf), Eqs. (6), (8) and (9), and the [original MATLAB implementation](../matlab/vortex_panel_method/vortex_panel.m).
- R. C. Potter and C. P. van Dam, [NASA CR-199610, §2, p. 5](https://ntrs.nasa.gov/api/citations/19960003144/downloads/19960003144.pdf#page=12), multi-element airfoil aerodynamics.
- [An Experimental Investigation of the Confluent Boundary Layer on a High-Lift System](https://ntrs.nasa.gov/api/citations/19980002796/downloads/19980002796.pdf#page=7), introduction, circulation effect.
- [McDonnell Douglas geometry and test installation](https://ntrs.nasa.gov/api/citations/20020012701/downloads/20020012701.pdf#page=4), NASA Langley.
- S. M. Klausmeyer and J. C. Lin, [NASA TM-112858](https://ntrs.nasa.gov/api/citations/19970027380/downloads/19970027380.pdf#page=20), Table 3, configuration A. The corrected angles correspond to the Mach 0.20, Reynolds number 9 million runs. Total lift values come from `clalpha_exp.dat` in the [HLPW-4 auxiliary case](https://aiaa-hlpw.org/HLPW/index-workshop4.html).
