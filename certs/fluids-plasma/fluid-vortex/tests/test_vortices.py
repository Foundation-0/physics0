"""Point-vortex controls including similarity, energy and symmetry modes."""

from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import vortices as v

TRIANGLE = [(3, 0, 0), (5, 8, 0), (Q(-15, 8), 5, 7)]
SQUARE = [(1, 1, 0), (1, 0, 1), (1, -1, 0), (1, 0, -1)]


class PointTests(unittest.TestCase):
    def test_first_integrals(self):
        c = v.invariants(TRIANGLE)
        self.assertEqual(c["circulation"], Q(49, 8))
        self.assertEqual(c["impulse"], [Q(-105, 8), Q(-245, 8)])
        self.assertEqual(c["angular"], Q(725, 4))
        self.assertEqual(c["distance_squared"], [64, 74, 58])
        self.assertEqual(c["derivatives"], [0] * 5)
        self.assertEqual([c[k] for k in ("harmonic", "virial", "area")], [0, 0, 28])

    def test_collapse_in_both_orientations(self):
        for rows in permutations(TRIANGLE):
            c = v.invariants(rows)
            self.assertEqual(c["motion"], "collapse")
            self.assertEqual(c["collapse_time"], Q(8584, 105))
            for d, rate in zip(c["distance_squared"], c["distance_rates"]):
                self.assertEqual(d + rate * c["collapse_time"], 0)
            mirror = v.invariants([(g, x, -y) for g, x, y in rows])
            self.assertEqual(mirror["motion"], "expansion")
            self.assertNotIn("collapse_time", mirror)
            self.assertEqual(mirror["scale_squared_rate"], -c["scale_squared_rate"])

    def test_similarity_center_and_time_scaling(self):
        # The center of circulation is (5, -15/7).
        for factor in (Q(2, 3), 15, Q(19, 23)):
            other = [(g, 5 + factor * (x - 5), -Q(15, 7) + factor * (y + Q(15, 7)))
                     for g, x, y in TRIANGLE]
            c = v.invariants(other)
            self.assertEqual(c["collapse_time"], factor**2 * Q(8584, 105))
            equal = v.compare(TRIANGLE, other)
            self.assertFalse(equal.pop("rigid_distances"))
            self.assertTrue(all(equal.values()))

    def test_obstructions(self):
        for g, x, y, harmonic, moment in [(Q(-15, 8), 5, 6, 0, 195),
                                          (-2, 5, 7, -1, -64),
                                          (Q(-40, 17), 5, 6, Q(-65, 17), 0),
                                          (Q(-15, 8), 12, 0, 0, 0)]:
            c = v.invariants(TRIANGLE[:2] + [(g, x, y)])
            self.assertEqual(c["motion"], "obstructed")
            self.assertEqual((c["harmonic"], c["virial"]), (harmonic, moment))

    def test_equal_moments_different_energy(self):
        skew = [SQUARE[0], (1, Q(3, 5), Q(4, 5)), SQUARE[2], (1, Q(-3, 5), Q(-4, 5))]
        flags = v.compare(SQUARE, skew)
        self.assertFalse(flags.pop("hamiltonian"))
        self.assertFalse(flags.pop("rigid_distances"))
        self.assertTrue(all(flags.values()))
        rotated = [(g, (3*x - 4*y) * Q(1, 5), (4*x + 3*y) * Q(1, 5)) for g, x, y in SQUARE]
        self.assertTrue(all(v.compare(SQUARE, rotated).values()))

    def test_exact_log_relations(self):
        huge = Q(2**500, 13)
        self.assertTrue(v._unit_product([(Q(12, 5), huge), (Q(25, 144), huge/2)]))
        self.assertFalse(v._unit_product([(Q(12, 5), huge), (Q(25, 144), huge/2 + 1)]))

    def test_dipole(self):
        result = v.invariants([(2, 0, 0), (-2, 3, 4)])
        self.assertEqual(result["velocities"], [(Q(-8, 25), Q(6, 25))] * 2)
        self.assertEqual(result["distance_rates"], [0])
        self.assertEqual(result["virial"], -100)

    def test_drift(self):
        impulse, virial = [r["result"] for r in v.records() if "binary64" in r["result"]]
        self.assertEqual(impulse["impulse"], [1, 1])
        self.assertEqual(impulse["binary64"]["impulse"], [0, 1])
        self.assertEqual(virial["virial"], -15)
        self.assertEqual(virial["binary64"]["virial"], 128)
        self.assertEqual(virial["motion"], "obstructed")

    def test_reject(self):
        for rows in ([], [(1, 0, 0)], [(1, 1, 0), (2, 1, 0)],
                     [(0, 3, 2), (1, 0, 0)], [(1.0, 1, 1), (2, 0, 0)]):
            with self.assertRaises(ValueError):
                v.invariants(rows)
        with self.assertRaises(ValueError):
            v.compare(TRIANGLE, SQUARE)


class PolygonTests(unittest.TestCase):
    def test_threshold(self):
        for n in range(2, 81):
            state = "stable" if n < 7 else "marginal" if n == 7 else "unstable"
            c = v.polygon(n)
            self.assertEqual(c["stability"], state)
            self.assertEqual(c["omega"], Q(n - 1, 2))
            self.assertEqual(c["lambda_squared"], c["lambda_squared"][::-1])
        self.assertEqual(v.polygon(7)["lambda_squared"], [-9, -5, 0, 0, -5, -9])
        self.assertEqual(v.polygon(8)["lambda_squared"][3], 8)
        self.assertEqual(v.polygon(8)["growing_mode"], 4)
        self.assertEqual(v.polygon(8)["rational_growth"], [])
        self.assertEqual(v.polygon(10)["rational_growth"], [[4, 6], [6, 6]])

    def test_square_relative_equilibrium(self):
        omega = v.polygon(4)["omega"]
        result = v.invariants(SQUARE)
        self.assertEqual(result["velocities"], [(-omega*y, omega*x) for _, x, y in SQUARE])
        self.assertEqual(result["distance_rates"], [0] * 6)

    def test_units(self):
        a = v.polygon(8, -2, Q(3, 4))
        self.assertEqual(a["omega"], Q(-112, 9))
        self.assertEqual(a["lambda_squared"][3], 8 * Q(32, 9)**2)
        for args in [(1,), (2.0,), (7, 0), (8, 1, -1)]:
            with self.assertRaises(ValueError):
                v.polygon(*args)


if __name__ == "__main__":
    unittest.main()
