import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose

from panel_methods import linear_vortex, multi_element, naca4

ROOT = Path(__file__).resolve().parents[2]
OCTAVE = shutil.which("octave-cli")


def contours(name):
    folder = ROOT / "coordinates" / name
    return [np.loadtxt(folder / f"{key}.dat") for key in ("slat", "main", "flap")]


class MultiElementTests(unittest.TestCase):
    def test_single_body(self):
        foil = naca4("2412", 80, 2)
        a = linear_vortex(foil, 4)
        b = multi_element([foil.nodes], 4, foil.chord)
        assert_allclose(a.cp, b.cp, atol=1e-11)
        assert_allclose(b.cl_elements, [a.cl], atol=1e-11)

    def test_contours(self):
        xy = naca4("0012").nodes
        for bad in ([], [xy[:-1]], [xy[::-1]], [np.vstack((xy, xy[-1]))]):
            with self.assertRaises(ValueError):
                multi_element(bad)

    def test_clark_y(self):
        loops = contours("clark-y")
        base = multi_element(loops[:2], 6)
        sol = multi_element(loops, 6)
        assert_allclose(sol.cl_elements, [0.2803639551, 1.6502999266, 0.2059187301], atol=1e-9)
        self.assertAlmostEqual(base.cl, 1.1587652876, places=8)
        change = sol.cl_elements[:2] - base.cl_elements
        self.assertAlmostEqual(change.sum()/(sol.cl-base.cl), 0.789409816, places=7)
        swap = multi_element(loops[::-1], 6)
        assert_allclose(swap.cl_elements[::-1], sol.cl_elements, atol=1e-10)

    def test_30p30n(self):
        sol = multi_element(contours("30p30n"), 21.34)
        self.assertEqual(sol.matrix.shape, (1003, 1003))
        assert_allclose(sol.matrix @ sol.strengths, sol.rhs, atol=1e-10)
        assert_allclose(sol.cl_elements.sum(), sol.cl, atol=1e-11)
        self.assertAlmostEqual(sol.cl, 5.3405956396, places=8)
        self.assertEqual(sol.starts[916], 918)
        assert_allclose([sol.normal[560, 916], sol.tangent[560, 916]],
                        [0.001122040506, 0.000186024131], atol=1e-11)
        assert_allclose(sol.normal.sum(axis=1), sol.rhs[:-3], atol=1e-10)
        dx, dy = np.vstack([np.diff(xy, axis=0) for xy in contours("30p30n")]).T
        free = np.cos(np.arctan2(dy, dx) - np.deg2rad(sol.alpha_deg))
        assert_allclose(sol.tangent.sum(axis=1) + free, sol.vt, atol=1e-10)
        for offset, end in [(0, 240), (241, 745), (746, 1002)]:
            self.assertAlmostEqual(sol.strengths[offset]+sol.strengths[end], 0, places=11)

    @unittest.skipUnless(OCTAVE, "Requires octave-cli")
    def test_matlab(self):
        for case, angle in [("clark-y", 6), ("30p30n", 21.34)]:
            sol = multi_element(contours(case), angle)
            with tempfile.TemporaryDirectory() as tmp:
                out = Path(tmp) / "pressure.dat"
                name = out.as_posix().replace("'", "''")
                command = (
                    "addpath('matlab/vortex_panel_method'); "
                    f"d='coordinates/{case}/'; "
                    "xy={load([d 'slat.dat']),load([d 'main.dat']),load([d 'flap.dat'])}; "
                    f"r=multi_element(xy,{angle}); "
                    f"dlmwrite('{name}',[r.cl_elements;r.cp;r.normal(:,end);r.tangent(:,end)],"
                    "'precision','%.17g');"
                )
                subprocess.run([OCTAVE, "-qf", "--eval", command], cwd=ROOT, check=True, timeout=90)
                assert_allclose(np.loadtxt(out), np.r_[sol.cl_elements, sol.cp, sol.normal[:, -1],
                                                       sol.tangent[:, -1]], rtol=1e-8, atol=1e-9)
