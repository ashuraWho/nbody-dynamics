from pathlib import Path
import tempfile
import unittest
import subprocess
import numpy as np
from reproduce import build, integrate, orbit


class Dynamics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        build()

    def test_binary(self):
        d = integrate("examples/binary.dat", 0.01, 600, stride=17)
        self.assertAlmostEqual(d["energy"][0], -0.125)
        self.assertAlmostEqual(d["time"][-1], 6.0)
        np.testing.assert_allclose(d["lz"], 0.25, atol=1e-13, rtol=0)
        np.testing.assert_allclose(d["px"], 0, atol=1e-14)

    def test_convergence(self):
        e1, _ = orbit(128)
        e2, _ = orbit(256)
        self.assertAlmostEqual(e1 / e2, 4, delta=0.03)

    def test_softened_energy(self):
        d = integrate("examples/binary.dat", 0.001, 100, epsilon=0.1)
        self.assertAlmostEqual(d["energy"][0], 0.125 - 0.25 / np.sqrt(1.01))
        self.assertLess(np.ptp(d["energy"]), 1e-9)

    def test_triple(self):
        d = integrate("examples/triple.dat", 0.0005, 12652, stride=80)
        self.assertLess(np.max(np.abs(d["px"])), 1e-12)
        self.assertLess(np.ptp(d["energy"]), 1e-5)
        self.assertLess(np.max(abs(d["x"][-3:] - d["x"][:3])), 0.001)

    def test_reject_invalid(self):
        with tempfile.TemporaryDirectory() as folder:
            f = Path(folder) / "input.dat"
            for row in ("1 0 0 0 0 0 0", "-1 1 1 1 0 0 0", "0 1 2"):
                f.write_text("1 0 0 0 0 0 0\n" + row)
                with self.assertRaises(subprocess.CalledProcessError):
                    integrate(f, 0.1, 10)

    def test_nonintegral_step_count(self):
        with self.assertRaises(subprocess.CalledProcessError):
            integrate("examples/binary.dat", 0.1, "2.5")
