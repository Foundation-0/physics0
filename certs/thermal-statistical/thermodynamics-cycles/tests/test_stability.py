"""Exact examples, polynomial identities, domain errors and a rounding trap."""

import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from thermocert.stability import binary64_slope, cases, evaluate, near_spinodal


def vdw(t, v, cv=4):
    return evaluate("van_der_waals", {"t": Q(t), "v": Q(v), "cv": Q(cv)})


def solution(x, omega):
    return evaluate("regular_solution", {"x": Q(x), "omega": Q(omega), "r": Q(2), "t": Q(3)})


class FluidTests(unittest.TestCase):
    def test_ideal_gas_mayer(self):
        for r in (Q(2), Q(17, 13), Q(5, 101)):
            state = {"t": Q(3), "v": Q(7, 9), "cv": Q(4), "r": r}
            z = evaluate("ideal_gas", state)
            self.assertEqual(z["status"], "stable")
            self.assertEqual(z["p"], 27 * r / 7)
            self.assertEqual(z["cp"], 4 + r)
            self.assertEqual(z["cp_minus_cv"], r)
            self.assertEqual(z["kappa_t"] * z["p"], 1)
            self.assertEqual(z["kappa_s"] * z["p"], 4 / (4 + r))

    def test_reduced_pressure_series(self):
        # Multiply p(v+h) through by its cubic denominator. Match coefficients
        # to order three without differentiating the quotient in the library.
        for v in (Q(2, 5), Q(3, 4), Q(1), Q(3, 2), Q(11)):
            for t in (Q(7, 8), Q(1), Q(9, 8)):
                z = vdw(t, v)
                d = 3 * v - 1
                den = (d * v**2, 3 * v**2 + 2 * v * d, 6 * v + d, 3)
                series = (z["p"], z["dp_dv"], z["d2p_dv2"] / 2, z["d3p_dv3"] / 6)
                for k, target in enumerate((8 * t * v**2 - 3 * d, 16 * t * v - 9, 8 * t, 0)):
                    self.assertEqual(sum(den[j] * series[k - j] for j in range(k + 1)), target)

    def test_critical_inflection(self):
        z = vdw(1, 1)
        self.assertEqual(z["status"], "critical")
        self.assertEqual((z["p"], z["dp_dv"], z["d2p_dv2"], z["d3p_dv3"]), (1, 0, 0, -9))
        self.assertEqual((z["u_ss"], z["u_sv"], z["u_vv"], z["u_det"]), (Q(1, 4), -1, 4, 0))
        self.assertNotIn("kappa_t", z)

    def test_spinodal_crossing(self):
        # v = 2 has a stationary point away from the critical inflection.
        t = Q(25, 32)
        z = vdw(t, 2)
        self.assertEqual((z["status"], z["dp_dv"], z["variation"]), ("spinodal", 0, 0))
        self.assertNotEqual(z["d2p_dv2"], 0)
        tiny = Q(1, 10**100)
        self.assertEqual(vdw(t + tiny, 2)["status"], "stable")
        self.assertEqual(vdw(t - tiny, 2)["status"], "unstable")

    def test_negative_direction(self):
        z = vdw(Q(9, 10), 1)
        self.assertEqual(z["status"], "unstable")
        self.assertEqual((z["dp_dv"], z["u_det"]), (Q(3, 5), Q(-27, 200)))
        a, b = z["direction_s"], z["direction_v"]
        self.assertEqual((a, b), (4, 1))
        self.assertEqual(z["u_ss"] * a**2 + 2 * z["u_sv"] * a * b + z["u_vv"] * b**2,
                         Q(-3, 5))
        self.assertEqual(z["variation"], Q(-3, 5))
        self.assertNotIn("cp", z)

    def test_schur_relaxation(self):
        z = vdw(Q(6, 5), 1)
        self.assertEqual((z["cp"], z["cp_minus_cv"]), (20, 16))
        self.assertEqual((z["kappa_s"], z["kappa_t"]), (Q(1, 6), Q(5, 6)))
        self.assertEqual((z["schur_s"], z["schur_v"]), (Q(3, 50), Q(6, 5)))
        self.assertEqual((z["u_det"], z["g_det"]), (Q(9, 25), Q(25, 9)))

    def test_maxwell_and_legendre(self):
        for kind, state in cases():
            if kind == "regular_solution":
                continue
            z = evaluate(kind, state)
            self.assertEqual(z["dp_dt"], z["ds_dv"])
            self.assertEqual(z["u_sv"], -z["dp_dt"] * z["u_ss"])
            if z["status"] == "stable":
                self.assertEqual(z["dv_dt_p"], -z["ds_dp_t"])
                self.assertEqual(z["dt_dp_s"], z["dv_ds_p"])
                self.assertEqual(z["dt_dp_s"] * z["cp"], state["t"] * z["dv_dt_p"])
                self.assertEqual(z["g_tp"], z["dv_dt_p"])
                self.assertLess(z["g_tt"], 0)
                self.assertGreater(z["g_det"], 0)
                # H(U) diag(1,-1) H(G) = diag(-1,1).
                a, b, c = z["u_ss"], z["u_sv"], z["u_vv"]
                d, e, f = z["g_tt"], z["g_tp"], z["g_pp"]
                self.assertEqual((a*d - b*e, a*e - b*f, b*d - c*e, b*e - c*f), (-1, 0, 0, 1))

    def test_binary64_false_stability(self):
        state = near_spinodal()
        z = evaluate("van_der_waals", state)
        self.assertEqual(state["v"], Q(10000001, 10000000))
        self.assertEqual(z["status"], "unstable")
        self.assertEqual(z["dp_dv"], Q(6, 10000003000000225))
        self.assertEqual(binary64_slope(state["t"], state["v"]), -(2.0**-50))

    def test_domain_errors(self):
        base = {"v": Q(1), "t": Q(1), "cv": Q(1)}
        for bad in ({"t": Q(-1)}, {"cv": Q(0)}, {"v": Q(1, 3)}, {"v": Q(1, 4)},
                    {"t": 1.0}, {"v": 1}, {"cv": True}, {"r": Q(1)}):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                evaluate("van_der_waals", base | bad)
        for kind in ("ideal_gas", "regular_solution", "other"):
            with self.assertRaises(ValueError):
                evaluate(kind, base)
        with self.assertRaises(ValueError):
            evaluate("ideal_gas", base | {"r": Q(0)})


class SolutionTests(unittest.TestCase):
    def test_critical_composition(self):
        z = solution(Q(1, 2), 12)
        self.assertEqual(z["status"], "critical")
        self.assertEqual((z["g_xx"], z["g_xxx"], z["g_xxxx"]), (0, 0, 192))
        self.assertEqual(solution(Q(1, 2), 13)["status"], "unstable")
        self.assertEqual(solution(Q(1, 2), 11)["status"], "stable")
        self.assertEqual(solution(Q(1, 4), 16)["status"], "spinodal")

    def test_amount_hessian(self):
        z = solution(Q(1, 4), -2)
        self.assertEqual(z["g_xx"], 36)
        self.assertEqual((z["g_11"], z["g_12"], z["g_22"]), (Q(81, 4), Q(-27, 4), Q(9, 4)))
        self.assertEqual(z["g_12"], z["g_21"])
        self.assertEqual(z["g_det"], 0)
        swapped = solution(Q(3, 4), -2)
        self.assertEqual(z["g_11"], swapped["g_22"])
        self.assertEqual(z["g_xxx"], -swapped["g_xxx"])

    def test_composition_domain(self):
        for x in (0, 1, -1, Q(1001, 1000)):
            with self.assertRaises(ValueError):
                solution(x, 2)


if __name__ == "__main__":
    unittest.main()
