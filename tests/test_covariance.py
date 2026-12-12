"""Check the tensor implementation independently with spatial vector equations."""

from fractions import Fraction as Q
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from maxwell import lorentz


def dot(a, b):
    return sum(a[i] * b[i] for i in range(3))


def cross(a, b):
    return tuple(a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3))


def boosted(e, b, c, beta, gamma):
    """Keep the parallel component and boost the transverse plane."""
    speed2 = dot(beta, beta)
    if not speed2:
        return e, b

    def move(field, other, factor):
        parallel = dot(field, beta) / speed2
        mixing = cross(beta, other)
        result = []
        for i in range(3):
            along = parallel * beta[i]
            result.append(along + gamma * (field[i] - along + factor * mixing[i]))
        return tuple(result)

    return move(e, b, c), move(b, e, -1 / c)


def parse(text):
    return tuple(map(Q, text.split(",")))


class CovarianceTests(unittest.TestCase):
    def test_composite_as_boost_then_rotation(self):
        rows = [r for r in lorentz.records() if r["kind"] == "lorentz"]
        self.assertEqual(len(rows), 6)
        for row in rows:
            with self.subTest(record=row["id"]):
                # If M = diag(1,R) B, its time row determines B.
                # Subtract the rank-one boost correction to recover R.
                m = parse(row["matrix"])
                gamma = m[0]
                beta = tuple(-x / gamma for x in m[1:4])
                self.assertGreaterEqual(gamma, 1)
                self.assertEqual(gamma ** 2 * (1 - dot(beta, beta)), 1)
                rotation = [
                    tuple(m[4 * i + j] - m[4 * i] * m[j] / (1 + gamma) for j in (1, 2, 3))
                    for i in (1, 2, 3)
                ]
                for i, axis in enumerate(rotation):
                    self.assertEqual(dot(axis, axis), 1)
                    self.assertEqual(cross(rotation[i - 2], rotation[i - 1]), axis)
                    self.assertEqual(-gamma * dot(axis, beta), m[4 * (i + 1)])
                c = Q(row["c"])
                e, b = boosted(parse(row["e"]), parse(row["b"]), c, beta, gamma)
                for field, key in ((e, "e_prime"), (b, "b_prime")):
                    rotated = tuple(dot(axis, field) for axis in rotation)
                    self.assertEqual(rotated, parse(row[key]))
                self.assertEqual(dot(e, e) - c * c * dot(b, b), Q(row["i1"]))
                self.assertEqual(dot(e, b), Q(row["i2"]))

    def test_oblique_boost_with_longitudinal_fields(self):
        e, b, c = (1, -3, 5), (2, 5, Q(7, 2)), Q(7, 3)
        f = lorentz.tensor(e, b, c)
        for direction in ((2, -3, 6), (-6, 2, 3), (3, 6, 2)):
            for speed, gamma in ((Q(3, 5), Q(5, 4)), (Q(-12, 13), Q(13, 5))):
                beta = tuple(speed * x / 7 for x in direction)
                self.assertNotEqual(dot(beta, e) * dot(beta, b), 0)
                expected = boosted(e, b, c, beta, gamma)
                moved = lorentz.transform(f, lorentz.boost_vector(beta))
                self.assertEqual(lorentz.fields(moved, c), expected)


if __name__ == "__main__":
    unittest.main()
