"""Closed-form and exhaustive checks of the normalized scattering quantities."""

import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from maxwell.scattering import Gaussian, cutoff, dispersion, modes, multipole, records, two_port


class Guides(unittest.TestCase):
    def test_enumeration(self):
        for a, b in ((2, 1), (1, 1), (Q(3, 7), Q(11, 4))):
            for limit in (0, Q(1, 3), Q(5, 4), 5):
                expected = []
                for m in range(10):
                    for n in range(10):
                        q = Q(m*m, 1) / (a*a) + Q(n*n, 1) / (b*b)
                        if 0 < q <= limit:
                            expected.append((q, "TE", m, n))
                            if m and n:
                                expected.append((q, "TM", m, n))
                self.assertEqual(modes(a, b, limit), sorted(expected))

    def test_degeneracy(self):
        self.assertEqual(modes(2, 1, 1), [(Q(1, 4), "TE", 1, 0),
                                           (1, "TE", 0, 1), (1, "TE", 2, 0)])
        self.assertEqual(cutoff(2, 1, "TM", 1, 1), Q(5, 4))

    def test_dispersion(self):
        for offset, label in zip((-1, 0, 1), ("evanescent", "cutoff", "propagating")):
            delta = Q(offset, 10**100)
            self.assertEqual(dispersion(1+delta, 1), (delta, label))

    def test_invalid(self):
        for mode in (("TE", 0, 0), ("TM", 0, 1), ("TM", 1, 0), ("TE", -1, 2),
                     ("TE", 1, False), ("TEM", 1, 1)):
            self.assertRaises(ValueError, cutoff, 2, 1, *mode)
        self.assertRaises(ValueError, modes, 0, 1, 3)
        self.assertRaises(ValueError, modes, 1, 2, -1)
        self.assertRaises(TypeError, cutoff, 1.0, 1, "TE", 1, 1)
        self.assertRaises(ValueError, dispersion, -1, 1)


class Scattering(unittest.TestCase):
    def test_ports(self):
        cases = {r["id"]: (r["reciprocal"], r["lossless"], r["passive"])
                 for r in records() if r["kind"] == "port"}
        self.assertEqual(cases, {"port-through": (1, 1, 1), "port-splitter": (1, 1, 1),
                                 "port-phase": (1, 1, 1), "port-gyrator": (0, 1, 1),
                                 "port-attenuator": (1, 0, 1), "port-gain": (1, 0, 0),
                                 "port-forged": (1, 0, 0)})

    def test_coherent_gain(self):
        a, b = Gaussian(0, Q(3, 5)), Gaussian(Q(4, 5))
        matrix = ((a, b), (b, a.conjugate()))
        check = two_port(matrix)
        self.assertEqual(check["gram11"], check["gram22"])
        self.assertEqual(check["gram12"], "0,-24/25")
        self.assertEqual(check["defect_det"], "-576/625")
        # Input (1,i) has power 2. The forged splitter delivers 98/25.
        power = sum((x + y * Gaussian(0, 1)).norm2() for x, y in matrix)
        self.assertEqual(power, Q(98, 25))

    def test_multipole_disk(self):
        for x in range(-1, 10):
            for y in range(-5, 6):
                value = Gaussian(Q(x, 8), Q(y, 8))
                result = multipole(3, value)
                self.assertEqual(result["passive"], int((x-4)**2 + y*y <= 16))
                if result["passive"]:
                    self.assertLessEqual(Q(result["absorption"]), Q(7, 4))
                    self.assertLessEqual(Q(result["scattering"]), 7)
        self.assertEqual(multipole(3, Gaussian(1))["scattering"], "7")
        self.assertEqual(multipole(3, Gaussian(Q(1, 2)))["absorption"], "7/4")

    def test_bad_coefficients(self):
        self.assertRaises(ValueError, multipole, 0, Gaussian(1))
        self.assertRaises(TypeError, Gaussian, 0.25)
        self.assertRaises(TypeError, two_port, ((0, 1), (1, 0)))


if __name__ == "__main__":
    unittest.main()
