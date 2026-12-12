"""Analytic cross-checks for the exact optical models."""

import sys
import unittest
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from optics.physics import SCHEMA, cases, compute, covariance_det


class PhysicsTests(unittest.TestCase):
    def test_inventory(self):
        examples = list(cases())
        self.assertEqual(len(examples), len(set(examples)))
        self.assertEqual(Counter(kind for kind, _ in examples), {
            "splitter": 63, "hom": 30, "cavity": 48, "jc": 40,
            "airy": 27, "fock": 72, "squeeze": 15,
        })
        for kind, inputs in examples:
            result = compute(kind, *inputs)
            self.assertEqual(len(result), len(SCHEMA[kind][1]))
            for x in result:
                self.assertIn(type(x), (Q, int))
                self.assertLess(max(abs(x.numerator), x.denominator), 2**63)

    def test_invalid_domains(self):
        bad = [
            ("missing",), ("hom", 1), ("hom", True, 1), ("hom", 0.5, 1),
            ("hom", 0, -1), ("hom", 2, 1), ("hom", Q(1, 65), 0),
            ("splitter", -2, 0), ("splitter", 1, Q(1, 17)),
            ("cavity", 0, 1, 1), ("cavity", 1, 17, 0),
            ("jc", 1, Q(1, 2), 0, 1, 1), ("jc", 1, 1025, 0, 1, 1),
            ("jc", 1, 0, 0, 0, 1), ("jc", 1, 0, 0, 1, -1),
            ("jc", -1, 0, 0, 1, 1), ("jc", 1, 1, 17, 1, 1),
            ("airy", 1, 0), ("airy", Q(1, 5), 1), ("airy", Q(1, 2), -1),
            ("airy", Q(10000, 10001), 0), ("fock", 0, 0), ("fock", 2, 3),
            ("fock", 2, Q(1, 2)), ("fock", Q(3, 2), 1), ("fock", 1025, 0),
            ("squeeze", 0), ("squeeze", -1), ("squeeze", Q(1, 17)),
        ]
        for row in bad:
            with self.subTest(row=row), self.assertRaises(ValueError):
                compute(*row)

    def test_mach_zehnder(self):
        r, t = Q(3, 5), Q(4, 5)
        # A quarter turn on the first arm.
        self.assertEqual(compute("splitter", Q(1, 2), 1), (
            r, t, 0, 1, 0, r, 0, t, t*t, r*r, -r*t, r*t, r*r, t*t,
            Q(337, 625), Q(288, 625),
        ))
        for p in (Q(-1, 3), Q(2, 5), 1):
            self.assertEqual(compute("splitter", p, 0)[8:], (1, 0, 0, 0, 1, 0, 1, 0))

    def test_balanced_hom(self):
        half = Q(1, 2)
        self.assertEqual(compute("hom", half, 1), (half, 0, half, half, 0, half, 1))
        self.assertEqual(compute("hom", half, 0), (half, 0, half, half/2, half, half/2, 1))
        self.assertEqual(compute("hom", half, half)[4], Q(1, 4))

    def test_unbalanced_visibility(self):
        R, T = Q(9, 25), Q(16, 25)
        _, amp, dist, _, p11, _, visibility = compute("hom", R, 1)
        self.assertEqual((amp, dist, p11), (Q(-7, 25), Q(337, 625), Q(49, 625)))
        self.assertEqual(visibility, 2*R*T / (R**2 + T**2))
        self.assertEqual(compute("hom", T, 1)[2:], compute("hom", R, 1)[2:])
        self.assertEqual(compute("hom", 0, 1)[-1], 0)

    def test_boundary_resonators(self):
        for c1, c2, trace in ((0, 0, 2), (2, 2, 2), (1, 1, -2), (0, 1, -2)):
            self.assertEqual(compute("cavity", 1, c1, c2)[7:], (1, trace, 1, 1))
        self.assertEqual(compute("cavity", 1, 1, 1)[3:7], (-1, 0, 0, -1))
        # Planar propagation is a shear even though it passes the trace test.
        self.assertEqual(compute("cavity", 1, 0, 0)[3:7], (1, 2, 0, 1))

    def test_cavity_growth(self):
        for left, right, trace in ((0, 2, -6), (3, 3, 14)):
            row = compute("cavity", 1, left, right)
            self.assertEqual(row[7:], (1, trace, 0, abs(trace)//2))
            # Negative characteristic polynomial at trace/2 proves a real
            # root further from zero on the same side.
            x = Q(trace, 2)
            self.assertLess(x*x - trace*x + 1, 0)
            self.assertGreater(row[-1], 1)
        self.assertEqual(compute("cavity", 1, 0, Q(1, 2))[7:], (1, 0, 1, 1))

    def test_jaynes_cummings(self):
        self.assertEqual(compute("jc", 1, 0, 0, 1, 1), (4, 1, 4, 1))
        self.assertEqual(compute("jc", 1, 3, 3, 1, 5), (25, Q(1, 5), 0, 0))
        self.assertEqual(compute("jc", 1, 3, -3, 5, 1), (25, Q(1, 5), 0, 0))
        self.assertEqual(compute("jc", Q(1, 2), 0, 0, 5, 1)[2:], (-2, 0))

    def test_pi_enclosure(self):
        # Machin's identity follows by doubling the angle with tangent 1/5
        # twice, then subtracting the angle with tangent 1/239.
        a, b = Q(1, 5), Q(1, 239)
        t = a
        for _ in range(2):
            t = 2*t / (1 - t*t)
        self.assertEqual((t - b) / (1 + t*b), 1)

        def series(x, terms):
            return sum((-1)**j * x**(2*j + 1) / (2*j + 1) for j in range(terms))

        lower = 16*series(a, 6) - 4*series(b, 5)
        upper = 16*series(a, 5) - 4*series(b, 6)
        self.assertLess(Q(333, 106), lower)
        self.assertLess(lower, upper)
        self.assertLess(upper, Q(355, 113))

    def test_airy_half_width(self):
        self.assertEqual(compute("airy", Q(9, 10), Q(1, 360))[:4],
                         (360, 1, Q(1, 2), Q(1, 360)))
        for R in (Q(1, 4), Q(1, 2), Q(9, 10), Q(9999, 10000)):
            F, peak, T, h, lo, hi, left, right, fmin, fmax = compute("airy", R, 0)
            self.assertEqual(peak, T)
            self.assertEqual(h * F, 1)
            self.assertLessEqual(lo*lo, h)
            self.assertGreater(hi*hi, h)
            self.assertEqual(hi - lo, Q(1, 10**6))
            # Independent sine bounds t - t³/6 <= sin(t) <= t.
            self.assertLessEqual((left/2)**2, h)
            t = right / 2
            self.assertGreater(t - t**3/6, 0)
            self.assertGreater((t - t**3/6)**2, h)
            self.assertEqual(fmin*right, Q(333, 106))
            self.assertEqual(fmax*left, Q(355, 113))
        self.assertGreater(fmin, 30000)

    def test_truncated_ladder(self):
        for cutoff in (1, 8, 63):
            diagonal = [compute("fock", cutoff, n)[2] for n in range(cutoff + 1)]
            self.assertEqual(diagonal, [1] * cutoff + [-cutoff])
            self.assertEqual(sum(diagonal), 0)
            self.assertEqual(compute("fock", cutoff, cutoff)[-1], -cutoff - 1)

    def test_squeezing(self):
        for s in (Q(1, 16), Q(1), Q(5, 3), Q(16)):
            u, v, det, xvar, pvar, xp, area = compute("squeeze", s)
            self.assertEqual((u + v, u - v, det), (s, 1/s, 1))
            self.assertEqual((xvar, pvar, xp), (1/(4*s*s), s*s/4, 0))
            self.assertEqual(area, Q(1, 16))

    def test_covariance_obstruction(self):
        self.assertEqual(covariance_det(Q(5, 16), Q(5, 16), Q(3, 16)), Q(1, 16))
        # A diagonal product of 1/16 still fails for any nonzero correlation.
        for row in ((Q(1, 4), Q(1, 4), Q(1, 64)), (Q(1, 8), Q(1, 8), 0), (-1, -1, 0)):
            with self.subTest(row=row), self.assertRaises(ValueError):
                covariance_det(*row)


if __name__ == "__main__":
    unittest.main()
