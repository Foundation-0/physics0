"""Exact checks on both the reference grid and off-grid states."""

import sys
import unittest
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from shock import (GASES, entropy_ratio_power, expansion, isentropic, residuals,
                   rows, shock, verify)


class JumpTests(unittest.TestCase):
    def test_grid(self):
        grid = list(rows())
        self.assertEqual(Counter(r[0] for r in grid), {"S": 396, "X": 1, "I": 51})
        self.assertEqual(len(set(grid)), len(grid))
        for row in grid:
            verify(row)
            self.assertTrue(all(type(x) is Q for x in row[1:]))
            self.assertTrue(all(max(abs(x.numerator), x.denominator) < 2**63
                                for x in row[1:]))
            if row[0] != "I":
                self.assertEqual(set(residuals(row).values()), {Q(0)})

    def test_normal_diatomic(self):
        row = shock(Q(7, 5), 2)
        self.assertEqual(row[5:], (Q(8, 3), Q(45, 14), Q(3, 4), Q(27, 16),
                                   Q(1, 3), 4, Q(1, 3), 0, Q(3, 2)))
        self.assertGreater(entropy_ratio_power(row[1], row[6], row[5]), 1)
        verify(row)

    def test_oblique_moving_front(self):
        row = shock(Q(7, 5), 2, Q(-2, 3), Q(3, 4))
        verify(row)
        # The normal component crosses the sonic point while the flow
        # remains supersonic when measured with both velocity components.
        self.assertEqual(row[7], Q(1, 12))
        self.assertEqual(row[9:13], (Q(1, 3), Q(25, 4), Q(5, 3), Q(1, 2)))
        wrong_turn = row[:12] + (Q(0), row[13])
        self.assertNotEqual(residuals(wrong_turn)["tangential momentum"], 0)
        with self.assertRaises(ValueError):
            verify(wrong_turn)

    def test_translation(self):
        d = -Q(25, 7)
        for g in GASES:
            rest = shock(g, Q(16, 9), q=Q(5, 12))
            moving = shock(g, Q(16, 9), d, Q(5, 12))
            self.assertLess(moving[7], 0)
            self.assertEqual(moving[7] - d, rest[7])
            self.assertEqual(moving[4:7] + moving[8:], rest[4:7] + rest[8:])
            verify(moving)

    def test_arbitrarily_weak_compression(self):
        for g in GASES:
            row = shock(g, 1 + Q(1, 2**100))
            verify(row)
            self.assertGreater(row[5], 1)
            self.assertLess(row[9], 1)
            self.assertGreater(entropy_ratio_power(g, row[6], row[5]), 1)

    def test_strong_limit(self):
        for g, limit in zip(GASES, (4, 6, 7, 3)):
            row = shock(g, 10**24)
            verify(row)
            self.assertTrue(0 < limit - row[5] < Q(1, 10**45))
            for forged in (Q(limit), limit + Q(1, 2**20)):
                with self.assertRaisesRegex(ValueError, "ceiling"):
                    verify(row[:5] + (forged,) + row[6:])

    def test_expansion_is_inadmissible(self):
        row = expansion()
        verify(row)
        self.assertEqual(row[2], Q(1, 2))
        self.assertEqual(row[5:10], (Q(2, 7), Q(5, 56), Q(7, 4), Q(7, 16), 7))
        self.assertEqual(set(residuals(row).values()), {Q(0)})
        rho, p = row[5:7]
        self.assertLess(p**5, Q(5, 7)**5 * rho**7)
        self.assertEqual(entropy_ratio_power(row[1], p, rho), Q(823543, 4194304))
        with self.assertRaises(ValueError):
            verify(("S",) + row[1:])
        with self.assertRaises(ValueError):
            verify(("X",) + shock(Q(7, 5), 2)[1:])

    def test_bad_inputs(self):
        for args in ((Q(6, 5), 2), (2, 1), (2, Q(1, 2)), (2, -3), (2, 2, 0, -1),
                     (2.0, 2), (2, 2, False), (2, "2")):
            with self.assertRaises(ValueError):
                shock(*args)
        for row in ((), (None,), [], ("S",), ("Z",), ("I", Q(2), 1, Q(3, 2), Q(1))):
            with self.assertRaises(ValueError):
                verify(row)
        with self.assertRaises(ValueError):
            residuals(("S", 2.0) + shock(2, 2)[2:])


class NozzleTests(unittest.TestCase):
    def test_stagnation_and_area(self):
        for g, t0, area_sq in ((Q(5, 3), Q(7, 3), Q(2401, 1024)),
                               (Q(7, 5), Q(9, 5), Q(729, 256)),
                               (Q(2), Q(3), Q(2))):
            row = isentropic(g, 2)
            self.assertEqual(row[3:], (t0, area_sq))
            verify(row)

    def test_strict_minimum(self):
        for g in (Q(5, 3), Q(7, 5), Q(2)):
            for delta in (Q(-1, 2**80), Q(0), Q(1, 2**80)):
                row = isentropic(g, 1 + delta)
                verify(row)
                if delta:
                    self.assertGreater(row[4], 1)
                    with self.assertRaises(ValueError):
                        verify(row[:4] + (Q(1),))
                else:
                    self.assertEqual(row[4], 1)

    def test_domain(self):
        for g, m in ((Q(4, 3), 1), (Q(7, 5), 0), (2, -1), (2, 0.5)):
            with self.assertRaises(ValueError):
                isentropic(g, m)


if __name__ == "__main__":
    unittest.main()
