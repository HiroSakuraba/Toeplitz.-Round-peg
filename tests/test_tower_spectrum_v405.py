from fractions import Fraction as Q
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
from tower_spectrum_v405 import action_census, envelope, report, tower, tube


class TowerSpectrum(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = report()

    def test_L_separates_both_actions_and_collapse(self):
        low, high = envelope(1, 7)
        self.assertTrue(7 < low < high < Q(17, 2) < 9)
        row = self.data["towers"]["L_2_7"]
        self.assertEqual(row["upper_spectral_value_by_v405"], "7")
        base, tier = row["residue_classes"]
        self.assertEqual((base["distance"], base["charts"], base["segments"]), ("2", 9, 1))
        self.assertEqual(base["side_squared_range"], ["2", "4"])
        self.assertEqual((tier["upper_action"], tier["charts"], tier["segments"]),
                         ("17/2", 5, 1))
        self.assertEqual(tier["side_squared_range"], ["1", "1"])

    def test_tube_outward_bounds_and_failure(self):
        data = tube(1, 7, Q(1, 32))
        self.assertEqual(data["area_lower"], "2161/256")
        self.assertEqual(data["gap_lower_millionths"], 179900)
        self.assertTrue(data["strict_gap"])
        self.assertFalse(tube(1, 7, Q(1, 25))["strict_gap"])
        for args in [(0, 7, 0), (1, 7, -1), (1, 7, Q(1, 2)), (1, 3, Q(1, 20))]:
            with self.assertRaises(ValueError):
                tube(*args)

    def test_homogeneity_at_boundary(self):
        scale = Q(5, 7)
        self.assertEqual(envelope(scale, 3*scale),
                         tuple(scale**2*u for u in envelope(1, 3)))

    def test_tier_threshold_and_unattained_base_midpoint(self):
        rows = self.data["towers"]
        base, tier = rows["offset"]["residue_classes"]
        self.assertEqual(base["side_squared_range"], ["10", "16"])
        self.assertEqual((tier["distance"], tier["segments"]), ("2", 0))
        self.assertEqual([r["distance"] for r in rows["two_tiers"]["residue_classes"]],
                         ["8", "9/2", "2"])
        self.assertEqual([r["distance"] for r in rows["short_first_tier"]["residue_classes"]],
                         ["9/2", "1/8"])

    def test_reflection_orientation_and_seam(self):
        polygon = tower(2, [(0, 1, 5)])
        opposite = [(2-x, y) for x, y in polygon]
        self.assertEqual(action_census(polygon), action_census(opposite[2:]+opposite[:2]))

    def test_invalid_geometry(self):
        for tiers in [[(0, 2, 1)], [(0, 1, 0)], [(0, 1, 3), (1, 2, 1)], [(-1, 1, 3)]]:
            with self.assertRaises(ValueError):
                tower(2, tiers)

    def test_recorded_report(self):
        self.assertEqual(self.data, json.loads((ROOT / "results/v405/tower-spectrum.json").read_text()))


if __name__ == "__main__":
    unittest.main()
