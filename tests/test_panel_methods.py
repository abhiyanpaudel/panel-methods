"""Run with python -m unittest discover -s tests after installing the package."""

import unittest

import numpy as np
from numpy.testing import assert_allclose

from panel_methods import linear_vortex, naca4, source_cylinder, source_panel, source_vortex


class GeometryTests(unittest.TestCase):
    def test_order_and_closure(self):
        foil = naca4("2212")
        self.assertEqual(foil.coordinates.shape, (61, 2))
        assert_allclose(foil.nodes[[0, 30, -1]], [[1, 0], [0, 0], [1, 0]], atol=1e-15)
        assert_allclose(foil.nodes, foil.coordinates[::-1])
        # Station 16 in the 60-panel MATLAB generator, counting from 1.
        assert_allclose(foil.coordinates[15], [0.500990978982294, 0.070039712389011],
                        atol=1e-14, rtol=0)
        x, y = foil.nodes.T
        self.assertLess(np.sum(x[:-1]*y[1:] - x[1:]*y[:-1]), 0)

    def test_thickness_measured_normal_to_camber(self):
        foil = naca4("4414", panels=100, chord=2.5)
        thickness = foil.upper - foil.lower
        assert_allclose(foil.camber, (foil.upper + foil.lower)/2, atol=1e-15)
        assert_allclose(np.linalg.norm(thickness, axis=1), 2*foil.half_thickness, atol=1e-15)
        x = foil.camber[:, 0] / foil.chord
        slope = 0.08*(0.4 - x) / np.where(x < 0.4, 0.4, 0.6)**2
        assert_allclose(thickness[:, 0] + slope*thickness[:, 1], 0, atol=1e-15)

    def test_symmetric_section(self):
        with np.errstate(all="raise"):
            foil = naca4("0012")
        assert_allclose(foil.camber[:, 1], 0)
        assert_allclose(foil.upper, foil.lower * [1, -1])

    def test_input_checks(self):
        for code in (12, "12", "abcd", "2.12", "0000", "0212", "2012"):
            with self.subTest(code=code), self.assertRaises(ValueError):
                naca4(code)
        for panels in (2, 51, 60.5):
            with self.assertRaises(ValueError):
                naca4("2412", panels=panels)
        for chord in (0, -2, np.inf, np.nan):
            with self.assertRaises(ValueError):
                naca4("0012", chord=chord)


class FlowTests(unittest.TestCase):
    def test_cylinder_analytical_pressure(self):
        flow = source_cylinder(radius=2.5)
        x, y = flow.midpoints.T
        theta = np.arctan2(y, x)
        assert_allclose(flow.cp, 1 - 4*np.sin(theta)**2, atol=1e-12, rtol=0)
        assert_allclose([flow.cl, flow.cd_pressure], 0, atol=1e-12)

    def test_airfoil_symmetry(self):
        foil = naca4("0012", panels=80)
        for solve in (source_panel, source_vortex, linear_vortex):
            result = solve(foil)
            assert_allclose(result.cp, result.cp[::-1], atol=1e-10)
            self.assertAlmostEqual(result.cl, 0, places=10)
        for solve in (linear_vortex, source_vortex):
            self.assertAlmostEqual(solve(foil, -4).cl, -solve(foil, 4).cl, places=10)
        with self.assertRaises(ValueError):
            source_panel(naca4("2412"))

    def test_2212_matlab_reference(self):
        # Unit chord, 200 panels, 3 degrees. Values from the repository scripts
        # executed with GNU Octave. The mixed code uses the signed angle.
        foil = naca4("2212", panels=200)
        for solve, cl, cp in (
            (linear_vortex, 0.58678232, [0.62112782, 0.01485746, 0.76301194, 0.61953240]),
            (source_vortex, 0.58626975, [0.51253042, 0.01371017, 0.75442000, 0.51253042]),
        ):
            with self.subTest(solver=solve.__name__):
                result = solve(foil, 3)
                self.assertAlmostEqual(result.cl, cl, places=7)
                assert_allclose(result.cp[[0, 66, 100, 199]], cp, rtol=0, atol=1e-7)
                assert_allclose(result.matrix @ result.strengths, result.rhs, atol=1e-11)
                assert_allclose(result.cp, 1 - result.vt**2)

    def test_kutta_conditions(self):
        foil = naca4("2412", panels=120)
        g = linear_vortex(foil, 4).strengths
        vt = source_vortex(foil, 4).vt
        self.assertAlmostEqual(g[0] + g[-1], 0, places=12)
        self.assertAlmostEqual(vt[0] + vt[-1], 0, places=12)

    def test_chord_scaling(self):
        for solve in (source_vortex, linear_vortex):
            unit = solve(naca4("4414", 80), -5.75)
            scaled = solve(naca4("4414", 80, chord=2.5), -5.75)
            assert_allclose(scaled.midpoints, 2.5*unit.midpoints, atol=1e-14)
            assert_allclose(scaled.cp, unit.cp, atol=1e-10)
            self.assertAlmostEqual(scaled.cl, unit.cl, places=10)

    def test_mixed_influence_on_both_sides(self):
        # Independent Cartesian quadrature, as in check_panel_influences.m.
        foil = naca4("2212", panels=200)
        result = source_vortex(foil, 3)
        edges = np.diff(foil.nodes, axis=0)
        lengths = np.linalg.norm(edges, axis=1)
        z, w = np.polynomial.legendre.leggauss(32)
        for i, j in [(73, 72), (60, 61)]:  # zero-based indices
            r = result.midpoints[i] - (foil.nodes[j] + (z[:, None]+1)/2 * edges[j])
            grad = r / np.sum(r*r, axis=1)[:, None]
            tx, ty = edges[i] / lengths[i]
            I = lengths[j]/2 * (w @ grad) @ [-ty, tx]
            self.assertAlmostEqual(result.matrix[i, j], I, places=11)
            # J enters the matrix only through the sum in its last column.
            others = np.arange(len(edges)) != i
            positions = foil.nodes[:-1][others, None] + (z[None, :, None]+1)/2 * edges[others, None]
            offsets = result.midpoints[i] - positions
            tangential = (offsets @ [tx, ty]) / np.sum(offsets**2, axis=2)
            total = (lengths[others] / 2) @ (tangential @ w)
            self.assertAlmostEqual(result.matrix[i, -1], total, places=10)
