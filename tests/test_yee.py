"""Independent field identities and explicit Nyquist modes."""

import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from maxwell import yee


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


class LatticeTests(unittest.TestCase):
    def test_wall_unknowns(self):
        grid = yee.YeeGrid((3, 3, 3), boundary="pec")
        self.assertEqual(len(grid.edges), 36)
        self.assertEqual(len(grid.faces), 54)
        for axis, *p in grid.edges:
            self.assertIn(p[axis], range(3))
            self.assertTrue(all(p[d] in (1, 2) for d in range(3) if d != axis))
        for axis, *p in grid.faces:
            self.assertIn(p[axis], (1, 2))
        empty = yee.YeeGrid((1, 1, 1), boundary="pec")
        self.assertEqual(empty.step((), (), Q(1, 2)), ((), ()))
        self.assertEqual(empty.divergence(()), (Q(0),))

    def test_oriented_periodic_curl(self):
        grid = yee.YeeGrid((3, 3, 1), (Q(1, 2), Q(1, 3), 1))
        e = [3 * i - 5 * j if a == 2 else 0 for a, i, j, _ in grid.edges]
        expected = tuple(
            ((30 if j == 2 else -15), (12 if i == 2 else -6), 0)[a]
            for a, i, j, _ in grid.faces
        )
        self.assertEqual(grid.curl(e), expected)
        self.assertEqual(grid.divergence(expected), (0,) * 9)
        self.assertEqual(grid.step(e, [0] * 27, Q(1, 5))[1],
                         tuple(-Q(value, 5) for value in expected))

    def test_adjoint_and_div_curl(self):
        for boundary in ("pec", "periodic"):
            grid = yee.YeeGrid((2, 3, 4), (Q(2, 7), Q(3, 2), 1), boundary)
            e = [Q(j * j + 1, j + 1) for j in range(len(grid.edges))]
            h = [Q(2 * j - 1, j + 3) for j in range(len(grid.faces))]
            self.assertEqual(grid.complex_residual(), 0)
            self.assertEqual(grid.divergence(grid.curl(e)), (0,) * 24)
            self.assertNotEqual(dot(grid.curl(e), h), 0)
            self.assertEqual(dot(grid.curl(e), h), dot(e, grid.transpose(h)))

    def test_energy_and_nonzero_charge(self):
        for boundary in ("pec", "periodic"):
            grid = yee.YeeGrid((3, 2, 2), boundary=boundary)
            e = [Q(i % 5 - 2, 7) for i in range(len(grid.edges))]
            h = [Q(i % 7 - 3, 11) for i in range(len(grid.faces))]
            dt = Q(2, 5)
            div = grid.divergence(h)
            self.assertTrue(any(div))
            expected = (dot(e, e) + dot(h, h) - dt * dot(grid.curl(e), h)) / 2
            for _ in range(8):
                en, hn = grid.step(e, h, dt)
                self.assertEqual(grid.energy(e, h, hn), expected)
                self.assertEqual(grid.divergence(hn), div)
                self.assertNotEqual(en, e)
                e, h = en, hn

    def test_reject_invalid_grid_and_state(self):
        for shape in ((1, 1), (0, 2, 1), (1, False, 2), (1, 1, 1.0)):
            with self.assertRaises(ValueError):
                yee.YeeGrid(shape)
        with self.assertRaises(ValueError):
            yee.YeeGrid((2, 2, 2), boundary="open")
        with self.assertRaises(ValueError):
            yee.YeeGrid((2, 2, 2), (1, -1, 1))
        grid = yee.YeeGrid((1, 1, 1))
        for invalid in (1.0, True, "0"):
            with self.assertRaises(TypeError):
                grid.step((0, 0, 0), (1, invalid, 1), Q(1))
            with self.assertRaises(TypeError):
                grid.step((1, invalid, 1), (0, 0, 0), Q(1))
        with self.assertRaises(ValueError):
            grid.energy((), (0, 0, 0), (0, 0, 0))
        with self.assertRaises(ValueError):
            grid.step((1, 2, 3), (0, 0, 0), 0)


class CourantTests(unittest.TestCase):
    def test_checkerboard_matches_full_stencil(self):
        for h, norm, transverse in (
            ((1,), 1, (0, 1, 0)),
            ((Q(1, 3), Q(1, 4)), 5, (0, 0, 1)),
            ((1, Q(1, 2), Q(1, 2)), 3, (2, -1, 0)),
        ):
            n = len(h)
            grid = yee.YeeGrid((2,) * n + (1,) * (3 - n), h + (1,) * (3 - n))
            e0 = tuple(transverse[a] * (-1)**sum(point) for a, *point in grid.edges)
            for numerator in (999, 1000, 1001):
                dt = Q(numerator, norm * 1000)
                e, b = e0, (0,) * len(grid.faces)
                for _ in range(5):
                    e, b = grid.step(e, b, dt)
                q = Q(yee.cfl(h, dt, steps=5)["amplitude"])
                self.assertEqual(e, tuple(q * v for v in e0))

    def test_cfl_signs_and_growth(self):
        for dimension in (1, 2, 3):
            for s, expected in ((Q(999, 1000), "inside"), (Q(1), "edge"),
                                (Q(1001, 1000), "outside")):
                h, scale = {
                    1: ((1,), 1), 2: ((Q(1, 3), Q(1, 4)), 5),
                    3: ((1, Q(1, 2), Q(1, 2)), 3),
                }[dimension]
                row = yee.cfl(h, s / (2 * scale), c=2)
                self.assertEqual(row["regime"], expected)
                self.assertEqual(Q(row["discriminant"]), 16 * s**2 * (s**2 - 1))
                amplitude = Q(row["amplitude"])
                if s < 1:
                    self.assertLess(amplitude**2, 1 / (1 - s**2))
                elif s == 1:
                    self.assertEqual(amplitude, 257)
                else:
                    self.assertGreater(amplitude, 1_000_000)

    def test_bad_parameters(self):
        for h, dt, c, steps in (((), 1, 1, 1), ((1,) * 4, 1, 1, 1),
                                ((0,), 1, 1, 1), ((1,), 0, 1, 1),
                                ((1,), 1, -1, 1), ((1,), 1, 1, 0)):
            with self.assertRaises(ValueError):
                yee.cfl(h, dt, c, steps)
        with self.assertRaises(TypeError):
            yee.cfl((1,), 0.1)
        with self.assertRaises(ValueError):
            yee.drift(16)


class WitnessTests(unittest.TestCase):
    def test_energy_flux_and_monopole_records(self):
        for row, expected in (
            (yee.rollout(), "41963161/2000"),
            (yee.rollout("pec"), "7961933/1000"),
            (yee.rollout(monopole=True), "8395501/400"),
        ):
            self.assertEqual(row["energy"], expected)
            self.assertEqual(row["final_energy"], expected)
            self.assertEqual(row["div_initial"], "1" if row["id"] == "yee-monopole" else "0")
            for key in ("div_residual", "energy_residual", "curl_residual"):
                self.assertEqual(row[key], "0")

    def test_near_cutoff_drift(self):
        exact = yee.rollout("periodic", 32, shape=(2, 2, 2))
        self.assertEqual(exact["energy"], "5589607/1000")
        single, double = yee.drift(32), yee.drift(64)
        for key in ("dt", "steps", "shape", "spacing"):
            self.assertEqual(single[key], exact[key])
            self.assertEqual(double[key], exact[key])
        for key in ("div_residual", "energy_residual"):
            self.assertEqual(exact[key], "0")
            self.assertGreater(float.fromhex(double[key]), 0)
            self.assertGreater(float.fromhex(single[key]), float.fromhex(double[key]))


if __name__ == "__main__":
    unittest.main()
