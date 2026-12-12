"""Cross-check transport using explicit quadratic polynomials."""
import sys
import unittest
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from thermocert import transport


class Transport(unittest.TestCase):
    def test_all_small_symmetric(self):
        for a, b, d in product(range(-2, 3), repeat=3):
            state = dict(l11=Q(a), l12=Q(b), l21=Q(b), l22=Q(d), x1=Q(2), x2=Q(-3))
            out = transport.evaluate("onsager", state)
            self.assertEqual(out["sigma"], 4 * a - 12 * b + 9 * d)
            if min(a, d, a * d - b * b) < 0:
                x, y = out["witness_x1"], out["witness_x2"]
                self.assertLess(a * x**2 + 2 * b * x * y + d * y**2, 0)
                self.assertEqual(out["status"], "negative_production")
            elif a * d == b * b:
                self.assertEqual(out["status"], "semidefinite")
                self.assertNotIn("zt", out)
            else:
                self.assertEqual(out["status"], "positive_definite")
                self.assertEqual(out["zt"], Q(b * b, a * d - b * b))
                self.assertLess(out["coupling_squared"], 1)
                self.assertEqual(out["d1"] * out["d2"], a * d - b * b)

    def test_field_reversal(self):
        sigmas = set()
        for kind, state in transport.cases():
            if kind != "casimir":
                continue
            out = transport.evaluate(kind, state)
            if state["field"] == 3:
                self.assertEqual(out["status"], "negative_production")
                self.assertEqual(out["symmetric_det"], -3)
                self.assertEqual(out["sigma"], -2)
            elif state["m21"] != state["l12"]:
                self.assertEqual(out["status"], "reciprocity_violation")
            else:
                self.assertEqual(out["status"], "positive_definite")
                self.assertEqual(out["symmetric_det"], 11)
                self.assertNotIn("zt", out)
                sigmas.add(out["sigma"])
                for name in ("m11", "m12", "m21", "m22"):
                    bad = {**state, name: state[name] + 1}
                    self.assertEqual(transport.evaluate(kind, bad)["reciprocal"], "no")
            with self.assertRaises(ValueError):
                transport.evaluate(kind, {**state, "field": Q(0)})
        self.assertEqual(sigmas, {97})

    def test_broken_reciprocity(self):
        state = dict(l11=Q(2), l12=Q(2), l21=Q(-2), l22=Q(1), x1=Q(1), x2=Q(2))
        out = transport.evaluate("onsager", state)
        self.assertEqual(out["sigma"], 6)
        self.assertEqual(out["status"], "reciprocity_violation")
        self.assertNotIn("zt", out)

    def test_binary64_reverses_both_signs(self):
        for sign, state in zip((1, -1), transport.near_singular(), strict=True):
            out = transport.evaluate("onsager", state)
            self.assertEqual(out["symmetric_det"], Q(sign, 10**16))
            self.assertEqual(out["sigma"], state["l11"] * Q(sign, 10**16))
            for rounded in transport.binary64(state):
                self.assertLess(sign * rounded, 0)

    def test_reject_implicit_coercion(self):
        state = next(transport.near_singular())
        for invalid in (1, 1.0, True, "1", None):
            with self.assertRaises(ValueError):
                transport.evaluate("onsager", {**state, "x1": invalid})
        with self.assertRaises(ValueError):
            transport.evaluate("onsager", {**state, "extra": Q(2)})


if __name__ == "__main__":
    unittest.main()
