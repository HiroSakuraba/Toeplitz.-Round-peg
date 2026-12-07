import math
from pathlib import Path
import sys
import unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
from chord_convolution_v403 import (
    benchmark_shapes,
    chord_convolution_bound,
    ellipse_exact_chord_ratio,
    polygon_area,
)


class ChordConvolutionV403Tests(unittest.TestCase):
    def test_ellipse_exact_formula_strictly_below_one(self):
        self.assertAlmostEqual(ellipse_exact_chord_ratio(1.0, 1.0), 0.5, places=12)
        for ratio in (2.0, 3.0, 10.0, 100.0):
            val = ellipse_exact_chord_ratio(ratio, 1.0)
            self.assertGreater(val, 0.5)
            self.assertLess(val, 1.0)

    def test_circle_outward_bound_above_half_area(self):
        th = np.linspace(0.0, 2.0 * math.pi, 128, endpoint=False)
        circle = np.column_stack([np.cos(th), np.sin(th)])
        A = polygon_area(circle)
        u = chord_convolution_bound(circle, M=120, grid_n=4)
        self.assertGreater(u / A, 0.5)
        self.assertLess(u / A, 0.505)

    def test_strict_action_gaps_across_benchmark(self):
        rows = {r["name"]: r for r in benchmark_shapes()}
        for name in ("circle_128", "ellipse_3x1_128", "equilateral_triangle", "regular_pentagon", "v398_chamber_1"):
            self.assertTrue(rows[name]["strict_gap_8x8"], f"Expected strict gap on {name}")
            self.assertLess(rows[name]["rig_8x8_ratio"], rows[name]["v398_ratio"])
        if "v402_fifteen_gon" in rows:
            self.assertTrue(rows["v402_fifteen_gon"]["strict_gap_8x8"])
            self.assertLess(rows["v402_fifteen_gon"]["rig_8x8_ratio"], 1.0)
        # Non-convex L-shape improves over v398 even though 8x8 remains above 1
        self.assertLess(rows["L_shape_2_7"]["rig_8x8_ratio"], rows["L_shape_2_7"]["v398_ratio"])


if __name__ == "__main__":
    unittest.main()
