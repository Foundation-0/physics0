"""Exact integral and polynomial checks for the flow certificates."""

import sys
import unittest
from fractions import Fraction as Q
from itertools import product
from math import factorial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import flows


class CylinderTests(unittest.TestCase):
    def test_circle_moments_through_degree_five(self):
        rule = list(flows.circle_rule())
        self.assertEqual(len(set((x, y) for x, y, _ in rule)), 12)
        for x, y, w in rule:
            self.assertEqual(x * x + y * y, 1)
            self.assertGreater(w, 0)
        for i in range(6):
            for j in range(6 - i):
                expected = Q(0)
                if i % 2 == j % 2 == 0:
                    m, n = i // 2, j // 2
                    expected = Q(factorial(i) * factorial(j),
                                 4**(m + n) * factorial(m) * factorial(n) * factorial(m + n))
                actual = sum(w * x**i * y**j for x, y, w in rule)
                self.assertEqual(actual, expected, (i, j))

    def test_exterior_doublet_and_vortex(self):
        self.assertEqual(flows.cylinder_velocity(1, 4, 2, 2, 0), (3, 1))
        self.assertEqual(flows.cylinder_velocity(1, 4, 2, 0, -2), (6, 0))
        with self.assertRaises(ValueError):
            flows.cylinder_velocity(2, 1, 1, 1, 0)

    def test_boundary_parametrization(self):
        a, speed, k = Q(8, 5), Q(-7, 6), Q(4, 3)
        for i in range(-22, 23):
            t = Q(i, 7)
            x, y = a * (1 - t*t) / (1 + t*t), 2 * a * t / (1 + t*t)
            u, v = flows.cylinder_velocity(a, speed, k, x, y)
            self.assertEqual(x * u + y * v, 0)
            self.assertEqual(x * v - y * u, k - 2 * speed * y)

    def test_pressure_and_circulation_sign(self):
        for k in (Q(-3, 5), 0, Q(4, 7)):
            result = flows.certify(dict(case="cylinder", radius=2, speed=3, density=5, kappa=k))
            self.assertEqual(result["circulation_over_2pi"], k)
            self.assertEqual(result["force_over_2pi"], [0, -15 * k])
            for x, y, normal, tangent, pressure in result["boundary"]:
                self.assertEqual(x * x + y * y, 4)
                self.assertEqual(normal, 0)
                self.assertEqual(tangent, Q(k, 2) - 3 * y)
                self.assertEqual(pressure, Q(5, 2) * (9 - tangent * tangent))

    def test_pressure_without_lift(self):
        result = flows.certify(dict(case="cylinder", radius=1, speed=0, density=3, kappa=-2))
        self.assertEqual(result["force_over_2pi"], [0, 0])
        self.assertEqual({row[-1] for row in result["boundary"]}, {-6})


class PoiseuilleTests(unittest.TestCase):
    def test_channel_no_slip_and_flux(self):
        result = flows.certify(dict(case="plane", radius=3, drive=6, viscosity=2))
        self.assertEqual(result["profile"], [Q(27, 2), 0, Q(-3, 2)])
        self.assertEqual(result["wall_speed"], 0)
        self.assertEqual(result["wall_shear"], -18)
        self.assertEqual(result["mean"], 9)

    def test_pipe_reverse_pressure_gradient(self):
        result = flows.certify(dict(case="pipe", radius=3, drive=-6, viscosity=2))
        self.assertEqual(result["profile"], [Q(-27, 4), 0, Q(3, 4)])
        self.assertEqual(result["wall_speed"], 0)
        self.assertEqual(result["wall_shear"], 9)
        self.assertEqual(result["mean"], Q(-27, 8))

    def test_stress_balance_and_pde(self):
        for case, d in [("plane", 1), ("pipe", 2)]:
            for drive in [0, Q(13, 7), -4]:
                radius, mu = Q(7, 6), Q(3, 2)
                result = flows.certify(dict(case=case, radius=radius, drive=drive, viscosity=mu))
                c, b, a = result["profile"]
                self.assertEqual(2 * d * mu * a, -drive)
                self.assertEqual(b, 0)
                self.assertEqual(a * radius**2 + c, 0)
                self.assertEqual(d * result["wall_shear"], -radius * drive)
                self.assertEqual(result["force_per_perimeter"], 0)
                self.assertEqual(result["pde_over_viscosity"], [0])


class RayleighTests(unittest.TestCase):
    def test_simple_interior_root(self):
        result = flows.rayleigh([2, 1, -1, 1], -3, 1, Q(1, 3))
        self.assertEqual(result["curvature"], [-2, 6])
        self.assertEqual(result["candidate_order"], 1)
        self.assertEqual(result["verdict"], "necessary_condition_met")

    def test_even_multiplicity(self):
        result = flows.rayleigh([1, 0, 0, 0, 3], -1, 2, 0)
        self.assertEqual(result["candidate_order"], 2)
        self.assertEqual(result["verdict"], "no_growing_mode")

    def test_linear_and_noninflectional(self):
        for profile in [[1, 0, -1], [0, 1], [0], [10, 1, 1, 0, 1]]:
            result = flows.rayleigh(profile, -2, 2)
            self.assertEqual(result["verdict"], "no_growing_mode")

    def test_irrational_roots_and_walls(self):
        profile = [0, 0, -3, 0, 1]
        self.assertEqual(flows.rayleigh(profile, -1, 1)["sign_changes"], 2)
        self.assertEqual(flows.rayleigh(profile, 0, 1)["sign_changes"], 1)
        self.assertEqual(flows.rayleigh(profile, -Q(1, 2), Q(1, 2))["sign_changes"], 0)
        self.assertEqual(flows.rayleigh([0, 0, -6, 0, 1], -1, 1)["sign_changes"], 0)

    def test_factored_curvatures_with_shared_roots(self):
        for left, inside, right in product(range(4), repeat=3):
            poly = [1]
            for x, power in [(-1, left), (Q(-2, 3), inside), (0, 2), (Q(1, 2), 1), (1, right)]:
                for _ in range(power):
                    poly = [b - x * a for a, b in zip(poly + [0], [0] + poly)]
            profile = [0, 0] + [Q(c, (i + 1) * (i + 2)) for i, c in enumerate(poly)]
            result = flows.rayleigh(profile, -1, 1, Q(1, 2))
            self.assertEqual(result["sign_changes"], 1 + inside % 2)
            self.assertEqual(result["distinct_root_counts"][0], 2 + (inside > 0))

    def test_invalid_candidate_or_profile(self):
        for profile, point in [([0, 1], 0), ([0, 0, 1], 0), ([0, 0, 0, 1], 1),
                               ([1, 2, 0], None), ([], None)]:
            with self.assertRaises(ValueError):
                flows.rayleigh(profile, -1, 1, point)
        with self.assertRaises(ValueError):
            flows.rayleigh([1, 1], 1, 1)


class RecordTests(unittest.TestCase):
    def test_invalid_payloads(self):
        base = dict(case="pipe", radius=1, drive=1, viscosity=1)
        for p in [None, {}, dict(base, extra=0), dict(base, viscosity=0),
                  dict(base, radius=-1), dict(base, drive=True), dict(base, drive=1.0),
                  dict(case="cylinder", radius=2, speed=3, kappa=1, density=0),
                  dict(case="rayleigh", coefficients=[1], lower=0, upper=1, candidate=None)]:
            with self.assertRaises(ValueError):
                flows.certify(p)

    def test_records(self):
        records = flows.records()
        self.assertEqual(len(records), 18)
        for record in records:
            self.assertEqual(record["kind"], "flow")
            self.assertEqual(flows.certify(record["input"]), record["result"])


if __name__ == "__main__":
    unittest.main()
