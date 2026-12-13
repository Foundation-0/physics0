"""Exact periodic MAC identities and obstructions."""

import sys
import unittest
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import mac


class MacTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases = mac.records()

    def test_manufactured_split(self):
        nx, ny = 5, 3
        grid = mac.Grid(nx, ny)

        def p(x, y):
            return Q((x % nx)**2 + y % ny, 3)

        def s(x, y):
            return Q((x % nx) * (y % ny) + (y % ny)**2, 5)

        locations = [(x, y) for y in range(ny) for x in range(nx)]
        u = [p(x, y) - p(x - 1, y) + s(x, y) - s(x, y + 1) + Q(2, 7)
             for x, y in locations]
        v = [p(x, y) - p(x, y - 1) + s(x + 1, y) - s(x, y) - Q(3, 11)
             for x, y in locations]
        split = grid.decompose((u, v))
        self.assertEqual(split["phi"], [p(x, y) for x, y in locations])
        self.assertEqual(split["psi"], [s(x, y) for x, y in locations])
        self.assertEqual(split["mean"], [Q(2, 7), Q(-3, 11)])
        self.assertEqual(split["projected_divergence"], [0] * (nx * ny))
        self.assertEqual(split["inner_products"], [0, 0, 0])

    def test_compressible_gradient(self):
        result = self.cases[1]["result"]
        self.assertEqual(result["divergence"], [9, 6, 3, -3, -6, -9])
        self.assertEqual(result["vorticity"], [0] * 6)
        self.assertEqual(result["phi"], list(range(6)))
        self.assertEqual(result["psi"], [0] * 6)

    def test_solenoidal_and_harmonic(self):
        vortex = self.cases[2]["result"]
        self.assertEqual(vortex["divergence"], [0] * 9)
        self.assertEqual(vortex["circulation"], -4)
        self.assertEqual(vortex["vorticity"], [-4, 1, 1, 1, 0, 0, 1, 0, 0])
        constant = self.cases[3]["result"]
        self.assertEqual(constant["phi"] + constant["psi"], [0] * 16)
        self.assertEqual(constant["mean"], [Q(3, 5), Q(-4, 5)])

    def test_stokes_and_pressure_projection(self):
        case = self.cases[4]
        grid = mac.Grid(4, 3)
        field = case["input"]["u"], case["input"]["v"]
        result = case["result"]
        self.assertEqual(result["circulation"], Q(-7, 5))
        self.assertEqual(result["projected_circulation"], Q(-7, 5))
        rot = grid.rotated_gradient(result["psi"])
        projected = [[x + m for x in c] for c, m in zip(rot, result["mean"])]
        for rect in product(range(4), range(3), range(1, 5), range(1, 4)):
            loop = grid.stokes(field, rect)
            self.assertEqual(loop["circulation"], loop["integrated_vorticity"])
            self.assertEqual(grid.stokes(projected, rect), loop)
            if rect[2:] == (4, 3):
                self.assertEqual(loop["circulation"], 0)

    def test_nonorthogonal_fake_split(self):
        grid = mac.Grid(2, 2)
        zero = [[0] * 4] * 2
        a = [[1, -1, 0, 0], [0, 0, 0, 0]]
        b = [[-1, 1, 0, 0], [0, 0, 0, 0]]
        # Reconstruction is exact, yet the two purported components have dot product -2.
        with self.assertRaisesRegex(ValueError, "nonorthogonal"):
            grid.check_split(zero, a, b, zero)

    def test_wrong_subspaces(self):
        grid = mac.Grid(2, 2)
        zero = [[0] * 4] * 2
        a = grid.gradient([0, 1, 2, 0])
        b = grid.rotated_gradient([0, -1, 1, 0])
        with self.assertRaisesRegex(ValueError, "reconstruct"):
            grid.check_split(a, zero, zero, zero)
        for fake in ((a, zero, a, zero), (b, b, zero, zero), (b, zero, zero, b)):
            with self.assertRaises(ValueError):
                grid.check_split(*fake)

    def test_reject_bad_data(self):
        grid = mac.Grid(2, 2)
        with self.assertRaises(ValueError):
            grid.poisson([0, 0, 1, 0])
        payload = self.cases[0]["input"]
        for change in (dict(nx=1), dict(ny=3), dict(u=[0] * 3), dict(v=[1.0] * 4),
                       dict(rectangle=[0, 1, 3, 1]), dict(compare_binary64=1), dict(extra=1)):
            with self.assertRaises(ValueError):
                mac.certify({**payload, **change})

    def test_binary64_projection(self):
        result = self.cases[0]["result"]
        b = 2**50
        self.assertEqual(result["phi"], [0, b + Q(3, 8), Q(1, 8), Q(1, 4)])
        self.assertEqual(result["divergence"], [2*b + 1, -4*b - 1, 0, 2*b])
        self.assertEqual(result["projected_divergence"], [0] * 4)
        self.assertEqual(result["binary64_divergence"], [Q(-1, 4), Q(1, 2), 0, Q(-1, 4)])


if __name__ == "__main__":
    unittest.main()
