import unittest
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
from mpmath import iv, mp
from spiral_faces_v397 import PROFILES, certify, contact_control


class SpiralFaces(unittest.TestCase):
    def setUp(self):
        self.precision = mp.dps, iv.dps
        mp.dps, iv.dps = 80, 50

    def tearDown(self):
        mp.dps, iv.dps = self.precision

    def test_all_profiles(self):
        for p in PROFILES:
            with self.subTest(p=p):
                self.assertTrue(certify(p, 4096)["certified"])

    def test_small_offset_rejected(self):
        with self.assertRaises(ArithmeticError):
            certify("power_log", 10)

    def test_contact_scales(self):
        lower = contact_control(256, "1.5", 1)
        upper = contact_control(256, "1.5", 3)
        self.assertLess(float(lower["radius_A"]), 1e-13)
        self.assertGreater(float(upper["radius_A"]), 1e-3)

    def test_mixed_argument_identity(self):
        for w in [mp.mpc(".007",".002"), mp.mpc("-.011",".01")]:
            B, D, C = 1+w, 1+1j*w, 1+(1+1j)*w
            self.assertLess(abs(mp.arg(C)-mp.arg(B)-mp.arg(D)
                                +mp.im(mp.log1p(1j*w*w/C))), mp.mpf("1e-70"))


if __name__ == "__main__":
    unittest.main()
