"""Pure-formula checks for the CLASS curved-distance research helper."""
import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_class_curvature import C_KM_S, transverse_distance


class TransverseDistanceTests(unittest.TestCase):
    def test_flat_limit_is_identity(self):
        self.assertEqual(transverse_distance(1234.5, 0.0, 67.4), 1234.5)

    def test_curvature_sign_selects_open_or_closed_sine_map(self):
        chi, h0, ok = 4000.0, 67.4, 0.01
        beta = math.sqrt(ok) * h0 / C_KM_S
        self.assertAlmostEqual(transverse_distance(chi, ok, h0), math.sinh(beta * chi) / beta)
        self.assertAlmostEqual(transverse_distance(chi, -ok, h0), math.sin(beta * chi) / beta)
        self.assertGreater(transverse_distance(chi, ok, h0), chi)
        self.assertLess(transverse_distance(chi, -ok, h0), chi)

    def test_small_curvature_continuous_limit(self):
        chi, h0 = 2500.0, 67.4
        self.assertAlmostEqual(transverse_distance(chi, 1e-14, h0), chi, places=8)
        self.assertAlmostEqual(transverse_distance(chi, -1e-14, h0), chi, places=8)


if __name__ == "__main__":
    unittest.main()
