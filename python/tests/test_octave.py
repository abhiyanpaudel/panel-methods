from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import numpy as np
from numpy.testing import assert_allclose

from vortex_lattice_method import swept_wing
from panel_methods import linear_vortex, naca4, source_cylinder, source_panel, source_vortex

MATLAB = Path(__file__).resolve().parents[2] / "matlab"
OCTAVE = shutil.which("octave-cli")


def reference(script, answers, columns):
    source = MATLAB / script
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "result.csv"
        output = path.as_posix().replace("'", "''")
        statements = (
            "set(0,'defaultfigurevisible','off'); "
            f"{source.stem}; "
            f"dlmwrite('{output}', [{columns}]', 'precision','%.17g');"
        )
        run = subprocess.run(
            [OCTAVE, "-qf", "--no-history", "--eval", statements],
            cwd=source.parent, text=True, input=answers, capture_output=True, timeout=90,
        )
        if run.returncode:
            raise RuntimeError(run.stderr)
        return np.loadtxt(path, delimiter=",")


@unittest.skipUnless(OCTAVE, "Install octave-cli with a graphics toolkit for MATLAB comparisons")
class OctaveTests(unittest.TestCase):
    def test_generator(self):
        for code, chord in (("0012", 1), ("2212", 1), ("4414", 2.5)):
            with self.subTest(code=code):
                expected = reference("naca_4_digit_airfoil_generator.m", f"{code}\n{chord}\n", "xa;ya;yc")
                foil = naca4(code, chord=chord)
                assert_allclose(foil.coordinates, expected[:, :2], rtol=0, atol=1e-13)
                assert_allclose(foil.camber[::-1, 1], expected[:31, 2], rtol=0, atol=1e-13)

    def check_flow(self, script, inputs, flow, tol):
        expected = reference(script, inputs, "xmid;ymid;v;cp")
        assert_allclose(flow.midpoints, expected[:, :2], rtol=0, atol=1e-13)
        assert_allclose(flow.vt, expected[:, 2], rtol=0, atol=tol)
        assert_allclose(flow.cp, expected[:, 3], rtol=0, atol=tol)

    def test_lifting_methods(self):
        for code, chord, angle in (("2212", 1, 3), ("4414", 2.5, -5.75)):
            foil = naca4(code, 200, chord)
            inputs = f"{code}\n{chord}\n{angle}\n"
            with self.subTest(code=code, method="linear"):
                self.check_flow("vortex_panel_method/vortex_panel.m", inputs,
                                linear_vortex(foil, angle), 1e-8)
            with self.subTest(code=code, method="mixed"):
                self.check_flow("source_vortex_combination/source_vortex_combination.m",
                                inputs, source_vortex(foil, angle), 1e-10)

    def test_sources(self):
        self.check_flow("source_panel_method/source_panel_method_cylinder.m",
                        "", source_cylinder(), 1e-10)
        self.check_flow("source_panel_method/source_panel_method_symmetric_airfoil.m",
                        "0012\n1\n", source_panel(naca4("0012", 250)), 1e-7)

    def test_swept_wing(self):
        for N, M, angle, U in [(4, 1, 2, 13), (12, 10, 2, 20), (10, 3, -5.5, 18)]:
            name = "vlm_only_spanwise" if M == 1 else "vlm_chordwise_spanwise"
            inputs = f"{angle}\n{U}\n{N}\n" + (f"{M}\n" if M > 1 else "")
            ref = reference(f"vortex_lattice_method/{name}.m", inputs, "cl;g;w(:)")
            wing = swept_wing(angle, N, M, U=U)
            self.assertAlmostEqual(wing.cl, ref[0], places=12)
            assert_allclose(wing.g, ref[1:1+M*N], rtol=0, atol=1e-12)
            assert_allclose(wing.w.ravel(order="F"), ref[1+M*N:], rtol=0, atol=1e-11)
