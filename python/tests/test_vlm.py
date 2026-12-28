import unittest

import numpy as np
from numpy.testing import assert_allclose

from vortex_lattice_method import swept_wing
from vortex_lattice_method.vlm import _trefftz


class WingTests(unittest.TestCase):
    def test_figures_9_and_10(self):
        for N, M, cl in [(4, 1, 0.1202016906817889), (12, 10, 0.1142374593433585)]:
            wing = swept_wing(2, N, M)
            self.assertAlmostEqual(wing.cl, cl, places=12)
            assert_allclose(wing.w @ wing.g, wing.rhs, atol=2e-13)
            assert_allclose(wing.gamma, wing.gamma[::-1])
            self.assertAlmostEqual(wing.section_cl.mean(), wing.cl)

    def test_incidence(self):
        a, b = swept_wing(5), swept_wing(-5)
        self.assertAlmostEqual(a.cl, -b.cl)
        self.assertGreater(a.cdi, 0)
        self.assertAlmostEqual(a.cdi, b.cdi)
        self.assertEqual(swept_wing(0).cdi, 0)
        self.assertEqual(swept_wing(0).cl, 0)

    def test_scaling(self):
        a = swept_wing(3, 10, 3, sweep_deg=0, ar=8)
        b = swept_wing(3, 10, 3, sweep_deg=0, ar=8, b=7, U=23)
        assert_allclose(a.gamma*7*23, b.gamma, atol=1e-12)
        assert_allclose([a.cl, a.cdi], [b.cl, b.cdi])

    def test_elliptic_loading(self):
        # b = U = c = 1, so AR = 1 and CDi = CL**2 / pi
        errors = []
        for n in (60, 120, 240, 480):
            dy = 1/n
            y = (np.arange(n) + 0.5)*dy - 0.5
            gamma = np.sqrt(1 - (2*y)**2)
            down = _trefftz(gamma, dy)
            cl = 2*gamma.sum()*dy
            cdi = (gamma @ down)*dy
            errors.append(abs(cdi - cl**2/np.pi))
        self.assertTrue(np.all(np.diff(errors) < 0))
        self.assertAlmostEqual(cdi, np.pi/4, delta=0.002)
        self.assertAlmostEqual(down[n//2], 1, places=4)

    def test_inputs(self):
        for kw in [dict(N=0), dict(M=2.5), dict(ar=0), dict(U=0), dict(sweep_deg=90)]:
            with self.assertRaises(ValueError):
                swept_wing(**kw)
