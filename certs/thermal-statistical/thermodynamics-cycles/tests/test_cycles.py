"""Independent checks of cycle identities, model boundaries and flow balances."""

import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from thermocert.cycles import KINDS, cases, evaluate


class CycleTests(unittest.TestCase):
    def test_carnot_boundary(self):
        for dt in (Q(300), Q(1, 10**40)):
            x = dict(th=300 + dt, tc=Q(300), t0=Q(273), swing=Q(4, 7))
            out = evaluate("carnot", x)
            self.assertEqual(out["status"], "reversible")
            self.assertEqual(out["eta"], dt / x["th"])
            self.assertEqual(out["work"], dt * x["swing"])
            self.assertEqual(out["lost_work"], 0)

    def test_closed_engine_forgeries(self):
        for qc in (Q(400), Q(0), Q(500) - Q(1, 10**50)):
            x = dict(th=Q(600), tc=Q(300), t0=Q(280), qh=Q(1000), qc=qc, work=1000 - qc)
            out = evaluate("engine", x)
            self.assertEqual(out["status"], "obstruction")
            self.assertEqual(out["delta_u"], 0)
            self.assertGreater(out["eta"], Q(1, 2))
            self.assertEqual(out["s_gen"], (qc - 500) / 300)
            self.assertGreater(out["clausius"], 0)
            self.assertLess(out["lost_work"], 0)

    def test_refrigerator_signs(self):
        for w, status in [(90, "obstruction"), (100, "reversible"), (150, "irreversible")]:
            x = dict(th=Q(300), tc=Q(250), t0=Q(301), qh=Q(500 + w), qc=Q(500), work=Q(w))
            out = evaluate("refrigerator", x)
            self.assertEqual(out["cop"], Q(500, w))
            self.assertEqual(out["carnot_cop"], 5)
            self.assertEqual(out["status"], status)
            self.assertEqual(out["clausius"], Q(100 - w, 300))

    def test_first_law_precedes_bounds(self):
        for kind in ("engine", "refrigerator"):
            with self.assertRaises(ValueError):
                evaluate(kind, dict(th=Q(2), tc=Q(1), t0=Q(1), qh=Q(3), qc=Q(2), work=Q(2)))

    def test_compression_efficiencies(self):
        # Each row has the same temperature multiplier in both gas cycles.
        for g, volume, pressure, scale in (
            (Q(5, 3), Q(8), Q(32), Q(4)),
            (Q(7, 5), Q(243, 32), Q(2187, 128), Q(9, 4)),
            (Q(4, 3), Q(27, 8), Q(81, 16), Q(3, 2)),
        ):
            x = dict(gamma=g, tc=Q(300), th=Q(1800), t0=Q(290))
            for result in (evaluate("otto", dict(x, ratio=volume, cv=Q(3))),
                           evaluate("brayton", dict(x, ratio=pressure, cp=Q(4)))):
                self.assertEqual(result["scale"], scale)
                self.assertEqual(result["eta"], (scale - 1) / scale)
                self.assertEqual(result["qc"] * scale, result["qh"])
                self.assertEqual(result["t2"] * result["t4"], 540000)
                self.assertEqual(result["status"], "irreversible")

    def test_inexact_power_or_invalid_compression(self):
        base = dict(tc=Q(1), th=Q(5), t0=Q(2), gamma=Q(5, 3), cv=Q(2), ratio=Q(8))
        for invalid in (dict(ratio=Q(1)), dict(ratio=Q(4)), dict(ratio=Q(8, 3)),
                        dict(gamma=Q(2)), dict(th=Q(4))):
            with self.assertRaises(ValueError):
                evaluate("otto", dict(base, **invalid))
        x = dict(tc=Q(1), th=Q(5), t0=Q(2), gamma=Q(4, 3), cp=Q(3))
        with self.assertRaises(ValueError):
            evaluate("brayton", dict(x, ratio=Q(4)))

    def test_regenerative_effectiveness(self):
        x = dict(tc=Q(300), th=Q(1500), t0=Q(300), gamma=Q(4, 3), cp=Q(4), ratio=Q(16))
        simple = evaluate("brayton", x)
        for e in (Q(0), Q(1, 3), Q(1)):
            out = evaluate("regenerative", dict(x, effectiveness=e))
            self.assertEqual(out["work"], simple["work"])
            self.assertEqual(out["recovered"], 600 * e)
            self.assertEqual(out["qh"], 3600 - 600 * e)
            self.assertEqual(out["s_gen"], simple["s_gen"] - Q(8, 5) * e)
        with self.assertRaises(ValueError):
            evaluate("regenerative", dict(x, th=Q(1100), effectiveness=Q(1)))

    def test_constant_volume_and_constant_pressure_regeneration(self):
        x = dict(tc=Q(300), th=Q(600), t0=Q(300), swing=Q(2))
        for kind, capacity, sensible in (("stirling", {"cv": Q(2)}, 600),
                                         ("ericsson", {"cp": Q(3)}, 900)):
            for e in (Q(0), Q(3, 4), Q(1)):
                out = evaluate(kind, dict(x, effectiveness=e, **capacity))
                self.assertEqual(out["external"], (1 - e) * sensible)
                self.assertEqual(out["work"], 600)
                self.assertEqual(out["s_gen"], (1 - e) * sensible / 600)
                self.assertEqual(out["eta"] == Q(1, 2), e == 1)
            for bad in (Q(-1), Q(11, 10)):
                with self.assertRaises(ValueError):
                    evaluate(kind, dict(x, effectiveness=bad, **capacity))

    def test_exchanger_exergy(self):
        x = dict(heat=Q(100), tc=Q(200), th=Q(500), t0=Q(300))
        out = evaluate("exchanger", x)
        self.assertEqual(out["s_gen"], Q(3, 10))
        self.assertEqual(out["exergy_drop"], 90)

    def test_throttle(self):
        x = dict(t0=Q(240), p_in=Q(4), p_out=Q(1), h_in=Q(100), h_out=Q(100),
                 s_in=Q(-2, 3), s_out=Q(1, 3))
        self.assertEqual(evaluate("throttle", x)["lost_work"], 240)
        for bad in (dict(p_out=Q(4)), dict(h_out=Q(99))):
            with self.assertRaises(ValueError):
                evaluate("throttle", dict(x, **bad))

    def test_mixer_reference_invariance(self):
        for ref in (Q(0), Q(-1000), Q(10**30)):
            x = dict(t0=Q(290), m_a=Q(1), m_b=Q(2), m_out=Q(3),
                     h_a=ref, h_b=ref + 3, h_out=ref + 2,
                     s_a=ref, s_b=ref + 1, s_out=ref + Q(3, 4))
            self.assertEqual(evaluate("mixer", x)["lost_work"], Q(145, 2))
            for bad in (dict(m_a=Q(2)), dict(h_out=ref)):
                with self.assertRaises(ValueError):
                    evaluate("mixer", dict(x, **bad))

    def test_all_balances(self):
        self.assertEqual({kind for kind, _ in cases()}, KINDS)
        for kind, x in cases():
            out = evaluate(kind, x)
            with self.subTest(kind=kind, inputs=x):
                self.assertEqual(out["lost_work"], x["t0"] * out["s_gen"])
                self.assertEqual(out["lost_work"], out["exergy_drop"])
                self.assertEqual(out["status"] == "obstruction", out["s_gen"] < 0)
                if "gap" in out:
                    self.assertEqual(out["work"], out["qh"] - out["qc"])
                    self.assertEqual(out["s_gen"], -out["clausius"])
                    self.assertEqual(out["gap"] == 0, out["s_gen"] == 0)
                    self.assertEqual(out["gap"] > 0, out["s_gen"] > 0)

    def test_strict_schema_and_absolute_temperature(self):
        for kind, x in cases():
            for bad in (dict(x, extra=Q(1)), dict(x, t0=0.5), dict(x, t0=True),
                        dict(x, t0=300), dict(x, t0=Q(0)), {}):
                with self.assertRaises(ValueError):
                    evaluate(kind, bad)
        for tc in (Q(-100), Q(0), Q(300), Q(400)):
            with self.assertRaises(ValueError):
                evaluate("carnot", dict(th=Q(300), tc=tc, t0=Q(300), swing=Q(1)))
        with self.assertRaises(ValueError):
            evaluate("unknown", {})


if __name__ == "__main__":
    unittest.main()
