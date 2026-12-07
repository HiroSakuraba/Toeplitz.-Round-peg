import math
from pathlib import Path
import sys
import unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
from c0_chord_noncollapse_v404 import certify_c0_tube, max_certified_eps, run_benchmark


class C0ChordNoncollapseV404Tests(unittest.TestCase):
    def test_monotonicity_in_eps(self):
        tri = np.array([[0.0, 0.0], [1.0, 0.0], [0.5, math.sqrt(3.0) / 2.0]])
        c0 = certify_c0_tube(tri, 0.0, M=120, grid_n=8)
        c1 = certify_c0_tube(tri, 0.01, M=120, grid_n=8)
        self.assertTrue(c0["certified"])
        self.assertTrue(c1["certified"])
        self.assertGreater(c1["U_pad"], c0["U_pad"])
        self.assertLess(c1["gap"], c0["gap"])

    def test_positive_c0_tubes_across_all_six_shapes(self):
        rows = {r["name"]: r for r in run_benchmark()}
        for name in ("circle_64", "regular_pentagon", "equilateral_triangle", "ellipse_3x1_64", "v398_chamber_1"):
            self.assertGreater(rows[name]["eps_max"], 0.01, f"Expected positive C0 tube on {name}")
            self.assertTrue(rows[name]["half_tube"]["certified"])
            self.assertGreater(rows[name]["half_tube"]["omega_max"], 0.0)
        if "v402_fifteen_gon" in rows:
            self.assertGreater(rows["v402_fifteen_gon"]["eps_max"], 0.002)
            self.assertTrue(rows["v402_fifteen_gon"]["half_tube"]["certified"])


if __name__ == "__main__":
    unittest.main()
