"""Independent component formulas, frame reductions and rejection cases."""

from fractions import Fraction as Q
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from maxwell import lorentz as L


def vector(text):
    return tuple(map(Q, text.split(",")))


class LorentzTests(unittest.TestCase):
    def test_axis_boost_matches_vector_equations(self):
        c = Q(5, 3)
        e = (Q(-4, 7), 9, 2)
        b = (3, Q(5, 6), -4)
        f = L.tensor(e, b, c)
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            for t in (Q(-2, 3), Q(0), Q(1, 5), Q(999999, 1000000)):
                beta, gamma = L.parameters(t)
                self.assertEqual(gamma * gamma * (1 - beta * beta), 1)
                moved = L.transform(f, L.boost(i, t))
                u, v = L.fields(moved, c)
                self.assertEqual(u[i], e[i])
                self.assertEqual(v[i], b[i])
                self.assertEqual(u[j], gamma * (e[j] - c * beta * b[k]))
                self.assertEqual(u[k], gamma * (e[k] + c * beta * b[j]))
                self.assertEqual(v[j], gamma * (b[j] + beta * e[k] / c))
                self.assertEqual(v[k], gamma * (b[k] - beta * e[j] / c))
                self.assertEqual(L.transform(moved, L.boost(i, -t)), f)

    def test_right_handed_rotation(self):
        f = L.tensor((1, 2, 3), (4, 5, 6))
        moved = L.transform(f, L.rotation(2, 1))
        self.assertEqual(L.fields(moved), ((-2, 1, 3), (-5, 4, 6)))
        self.assertEqual(L.transform(moved, L.rotation(2, -1)), f)

    def test_invariants_through_noncommuting_sequence(self):
        e, b, c = (2, -1, 4), (0, 3, 1), 2
        f = L.tensor(e, b, c)
        for n in range(24):
            move = L.boost if n % 2 else L.rotation
            f = L.transform(f, move(n % 3, Q(n - 12, 15)))
            self.assertEqual(L.invariants(*L.fields(f, c), c), (-19, 1))
            self.assertEqual(L.tensor_invariants(f, c), (-19, 1))

    def test_frame_reduction(self):
        zero = (0, 0, 0)
        for e, b, expected in [
            ((3, 4, 0), (0, 0, 2), ((Q(9, 5), Q(12, 5), 0), zero)),
            ((0, 0, 6), (3, 4, 0), (zero, (Q(12, 5), Q(16, 5), 0))),
            ((1, 2, 3), zero, ((1, 2, 3), zero)),
            (zero, (3, 2, 1), (zero, (3, 2, 1))),
        ]:
            move = L.reduce_frame(e, b, 2)
            self.assertEqual(L.fields(L.transform(L.tensor(e, b, 2), move), 2), expected)

    def test_null_and_balanced(self):
        self.assertEqual(L.classify((0, 0, 0), (0, 0, 0)), "zero")
        self.assertEqual(L.classify((0, 2, 0), (0, 0, 1), 2), "null")
        self.assertEqual(L.classify((1, 2, 3), (1, 2, 3)), "balanced")
        self.assertEqual(L.classify((0, 2, 0), (0, 1, 0)), "electric-like")
        self.assertEqual(L.classify((0, 2, 0), (0, 1, 0), 3), "magnetic-like")

    def test_obstructions_to_perpendicular_reduction(self):
        for b in ((0, 1, 0), (1, 0, 0), (1, 0, 1)):
            with self.assertRaises(ValueError):
                L.reduce_frame((1, 0, 0), b)
        with self.assertRaisesRegex(ValueError, "irrational"):
            L.reduce_frame((2, 0, 0), (0, 1, 0))

    def test_speeds_and_axes(self):
        for t in (-2, -1, 1, 2):
            with self.assertRaises(ValueError):
                L.boost(0, t)
        for beta in ((1, 0, 0), (-2, 0, 0), (Q(3, 5), 0, Q(4, 5)), (0, 1, 1)):
            with self.assertRaisesRegex(ValueError, "below c"):
                L.boost_vector(beta)
        for axis in (-1, 3, True):
            for make in (L.boost, L.rotation):
                with self.assertRaises(ValueError):
                    make(axis, 0)

    def test_invalid_tensor_and_matrix(self):
        f = L.tensor((1, 2, 3), (4, 5, 6))
        with self.assertRaises(ValueError):
            L.fields(L.boost(0, 0))
        with self.assertRaises(ValueError):
            L.fields(f[:3])
        # A spatial reflection flips the pseudoscalar. A double reversal
        # preserves parity in spacetime but reverses the direction of time.
        for diagonal in ((1, 1, 1, -1), (-1, -1, 1, 1), (1, 1, 1, 2)):
            m = [[d if i == j else 0 for j in range(4)] for i, d in enumerate(diagonal)]
            with self.assertRaises(ValueError):
                L.transform(f, m)

    def test_exact_inputs_only(self):
        for x in (0.5, True, "1/2"):
            with self.assertRaises(TypeError):
                L.boost(0, x)
            with self.assertRaises(TypeError):
                L.tensor((x, 1, 0), (0, 0, 0))
        for c in (0, -1):
            with self.assertRaises(ValueError):
                L.invariants((1, 1, 1), (1, 1, 1), c)

    def test_cancellation_even_after_correct_rounding(self):
        row = next(r for r in L.records() if r["id"] == "lorentz-cancellation")
        y, z = vector(row["e_prime"])[1], vector(row["b_prime"])[2]
        self.assertEqual((y - z) * (y + z), 1)
        self.assertEqual((float(y), float(z)), (255999872.0, -255999872.0))
        self.assertEqual(row["binary64_i1"], "0x0.0p+0")
        self.assertEqual(Q(row["gamma"]), Q(1999998000001, 1999999))

    def test_replay_records(self):
        for row in L.records():
            if row["kind"] == "invalid-boost":
                self.assertGreaterEqual(abs(Q(row["beta"])), 1)
                continue
            c = Q(row["c"])
            m = vector(row["matrix"])
            matrix = [m[i:i + 4] for i in range(0, 16, 4)]
            f = L.tensor(vector(row["e"]), vector(row["b"]), c)
            e, b = L.fields(L.transform(f, matrix), c)
            self.assertEqual((e, b), (vector(row["e_prime"]), vector(row["b_prime"])))
            self.assertEqual(L.classify(e, b, c), row["classification"])
            self.assertEqual(L.invariants(e, b, c), (Q(row["i1"]), Q(row["i2"])))


if __name__ == "__main__":
    unittest.main()
