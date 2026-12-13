"""Algebra, certificate and rejection tests for the exact library."""

from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from qcert import channels, drift, processing, states
from qcert.exact import (
    I, ONE, ZERO, NotPSD, Q, add, adj, check_ldl, density, eigenvalue, eye,
    ldl, matrix, mul, obstruction, outer, pt, pure, sandwich, scale, trace,
    trace_b, transpose, unit,
)
from qcert.range_proof import prove_range


class Arithmetic(unittest.TestCase):
    def test_gaussian_field_operations(self):
        z = Q(F(2, 3), F(-5, 7))
        self.assertEqual(z * I, Q(F(5, 7), F(2, 3)))
        self.assertEqual(1 - z, Q(F(1, 3), F(5, 7)))
        self.assertEqual(z / F(-2, 3), Q(-1, F(15, 14)))
        self.assertEqual(z * z.conj(), Q(F(421, 441)))
        self.assertEqual(z.norm2(), F(421, 441))
        self.assertEqual(z / z, ONE)
        self.assertEqual((1 / z) * z, ONE)
        self.assertRaises(ZeroDivisionError, lambda: z / ZERO)
        self.assertFalse(z + (-z))
        self.assertRaises(ZeroDivisionError, lambda: z / 0)
        self.assertRaises(ValueError, z.real)

    def test_scalar_injection(self):
        for bad in (True, False, 0.5, 1j, "1/2", None):
            with self.subTest(value=bad):
                self.assertRaises(TypeError, Q, bad)
                self.assertRaises(TypeError, Q, 0, bad)
                self.assertRaises(TypeError, matrix, [[bad]])
                self.assertRaises(TypeError, scale, bad, eye(2))
                self.assertRaises(TypeError, lambda: ZERO * bad)

    def test_bad_shape(self):
        for a in ([], [[]], [[1], [2, 3]]):
            self.assertRaises(ValueError, matrix, a)
        self.assertRaises(ValueError, add)
        self.assertRaises(ValueError, add, eye(2), eye(3))
        self.assertRaises(ValueError, mul, eye(2), eye(3))
        self.assertRaises(ValueError, unit, 2, -1, 1)
        self.assertRaises(ValueError, unit, 2, 1, 2)

    def test_non_square_trace(self):
        for bad in ((), matrix([[1, 0]])):
            self.assertRaises(ValueError, trace, bad)
            self.assertRaises(ValueError, density, bad)
            for f in (pt, trace_b):
                self.assertRaises(ValueError, f, bad, 1, 1)

    def test_rectangular_adjoint(self):
        a = matrix([[1, I, 2], [I, 0, -1]])
        self.assertEqual(adj(a), matrix([[1, -I], [-I, 0], [2, -1]]))
        self.assertEqual(adj(adj(a)), a)
        self.assertEqual(mul(a, adj(a)), matrix([[6, -2-I], [-2+I, 2]]))

    def test_tensor_order_and_complex_linearity(self):
        a = add(scale(I, unit(6, 2, 3)), scale(2-I, unit(6, 1, 4)))
        expected = add(scale(I, unit(6, 0, 5)), scale(2-I, unit(6, 1, 4)))
        self.assertEqual(pt(a, 2, 3), expected)
        self.assertEqual(pt(expected, 2, 3), a)
        self.assertEqual(trace_b(a, 2, 3), scale(2-I, unit(2, 0, 1)))
        self.assertEqual(pt(a, 1, 6), transpose(a))
        self.assertEqual(pt(a, 6, 1), a)
        for f in (pt, trace_b):
            self.assertRaises(ValueError, f, a, 2, 2)
            self.assertRaises(ValueError, f, a, -2, -3)

    def test_pure_state_phase_and_normalization(self):
        a = pure((2, 2*I))
        self.assertEqual(a, scale(F(1, 2), matrix([[1, -I], [I, 1]])))
        self.assertEqual(a, pure((I, -1)))
        self.assertEqual(mul(a, a), a)
        self.assertEqual(outer((2, 2*I)), scale(8, a))
        self.assertRaises((ValueError, ZeroDivisionError), pure, (0, 0))


class Positivity(unittest.TestCase):
    def test_full_rank_complex(self):
        a = matrix([[2, 1-2*I], [1+2*I, 4]])
        result = ldl(a)
        self.assertEqual(result["L"], matrix([[1, 0], [Q(F(1, 2), 1), 1]]))
        self.assertEqual(result["d"], (F(2), F(3, 2)))
        self.assertTrue(all(type(d) is F for d in result["d"]))
        self.assertRaises(ValueError, obstruction, a)

    def test_zero_column_and_singular_tail(self):
        a = matrix([[0, 0, 0], [0, 1, I], [0, -I, 1]])
        f = ldl(a)
        self.assertEqual(f["d"], (F(0), F(1), F(0)))
        self.assertEqual(f["L"][2][1], -I)
        self.assertEqual(ldl(scale(0, eye(4)))["d"], (F(0),) * 4)

    def test_coupled_zero_after_elimination(self):
        a = matrix([[1, 1, 0], [1, 1, I], [0, -I, 1]])
        with self.assertRaises(NotPSD) as error:
            ldl(a)
        self.assertEqual((error.exception.index, error.exception.pivot), (1, F(0)))

    def test_negative_schur_complement(self):
        eps = F(1, 10**90)
        a = matrix([[1, I], [-I, 1-eps]])
        self.assertEqual(obstruction(a), {"index": 1, "pivot": -eps})

    def test_invalid_factors(self):
        cases = (
            (eye(1), (F(1),)),
            (eye(2), (1, 1)),
            (eye(2), (F(1), F(-1))),
            (matrix([[1, I], [0, 1]]), (F(1), F(1))),
            (matrix([[1, 0], [I, 1]]), (F(1), F(1))),
            (matrix([[-1, 0], [0, 1]]), (F(1), F(1))),
        )
        for lower, pivots in cases:
            with self.subTest(lower=lower, pivots=pivots):
                self.assertRaises(ValueError, check_ldl, eye(2), lower, pivots)

    def test_wrong_trace(self):
        self.assertRaises(ValueError, density, eye(2))
        self.assertRaises(NotPSD, density, matrix([[2, 0], [0, -1]]))

    def test_non_hermitian(self):
        a = states.fake_density()["input"]
        self.assertEqual(trace(a), ONE)
        self.assertNotEqual(a, adj(a))
        self.assertRaises(ValueError, density, a)
        self.assertRaises(ValueError, ldl, matrix([[I]]))

    def test_eigenpair(self):
        self.assertEqual(eigenvalue(channels.Y, (1, -I), -1), -2)
        self.assertRaises(ValueError, eigenvalue, eye(2), (0, 0), 1)
        self.assertRaises(ValueError, eigenvalue, eye(2), (1, 0), -1)


class Channels(unittest.TestCase):
    def test_choi_ranks_and_normalization(self):
        ranks = {"depolarizing": 4, "dephasing": 2, "bit-flip": 2,
                 "phase-flip": 2, "amplitude-damping": 2,
                 "werner-holevo": 3, "pauli": 4, "phase-gate": 1}
        examples = channels.examples()
        self.assertEqual(set(examples), set(ranks))
        for name, ks in examples.items():
            with self.subTest(channel=name):
                cert = channels.certify(ks, name)
                n = len(ks[0])
                self.assertEqual(cert["basis_checks"], n*n)
                self.assertEqual(sum(d > 0 for d in cert["factor"]["d"]), ranks[name])
                self.assertEqual(trace(cert["choi"]), Q(n))
                self.assertEqual(trace_b(cert["choi"], n, n), eye(n))
                self.assertEqual(cert["unital"], name != "amplitude-damping")

    def test_stinespring_complex_input(self):
        ks = channels.examples()["amplitude-damping"]
        v = channels.certify(ks)["isometry"]
        self.assertEqual(v, matrix([[1, 0], [0, F(3, 5)], [0, F(4, 5)], [0, 0]]))
        result = trace_b(sandwich(v, pure((1, I))), 2, 2)
        self.assertEqual(result, matrix([[F(17, 25), -2*I/5], [2*I/5, F(8, 25)]]))

    def test_choi_invariant_under_kraus_phases(self):
        ks = channels.examples()["pauli"]
        phased = tuple(scale(z, k) for z, k in zip((I, -1, -I, 1), reversed(ks)))
        left = channels.certify(ks)
        right = channels.certify(phased, "pauli")
        self.assertNotEqual(left["isometry"], right["isometry"])
        self.assertEqual(left["choi"], right["choi"])

    def test_transpose_is_positive_but_not_cp(self):
        cert = channels.transpose_obstruction()
        for rho in cert["inputs"]:
            density(transpose(rho))
        self.assertEqual(cert["quadratic_form"], -2)
        self.assertEqual(cert["eigenvalue"], -1)
        self.assertRaises(NotPSD, ldl, cert["choi"])

    def test_missing_kraus_term(self):
        cert = channels.non_tp()
        self.assertEqual(cert["lost_on_one"], F(9, 25))
        self.assertEqual(trace(cert["choi"]), Q(F(41, 25)))
        self.assertRaises(ValueError, channels.certify, cert["kraus"])

    def test_raw_exact_operators(self):
        raw = [[[1, 0], [0, I]]]
        self.assertEqual(channels.certify(iter(raw))["kraus"], (channels.S,))
        for bad in (False, 1.0, 1j):
            self.assertRaises(TypeError, channels.certify, [[[1, 0], [bad, 1]]])

    def test_bad_kraus_shape(self):
        for ks in ((), ((),), (matrix([[1, 2]]),), (eye(1), eye(2))):
            self.assertRaises(ValueError, channels.certify, ks)

    def test_bad_action_shape(self):
        for bad in ((), eye(1), eye(3), matrix([[1, 2, 3], [4, 5, 6]])):
            self.assertRaises(ValueError, channels.choi, 2, lambda _: bad)

    def test_false_channel_label(self):
        self.assertRaises(ValueError, channels.certify, (eye(2),), "dephasing")
        self.assertRaises(ValueError, channels.formula, "unknown", eye(2))


class Entanglement(unittest.TestCase):
    def test_werner_endpoints(self):
        for sign in (-1, 1):
            cert = states.werner(F(sign, 3))
            self.assertTrue(cert["ppt"])
            self.assertEqual(cert["mixture_weight"], (1+sign)//2)
            self.assertEqual(cert["rho"], states.product_mixture(sign))
        self.assertEqual(states.werner(F(1, 3))["pt_factor"]["d"][-1], 0)

    def test_werner_fine_threshold(self):
        for delta in (-1, 0, 1):
            p = F(1, 3) + F(delta, 10**80)
            cert = states.werner(p)
            self.assertEqual(cert["ppt"], delta <= 0)
            self.assertEqual(cert["spectrum"], ((1+p)/4,) * 3 + ((1-3*p)/4,))
            self.assertEqual(cert["expectation"], F(-3*delta, 4*10**80))

    def test_singlet(self):
        cert = states.werner(1)
        self.assertFalse(cert["ppt"])
        self.assertEqual(cert["expectation"], F(-1, 2))
        self.assertEqual(cert["obstruction"], {"index": 0, "pivot": F(0)})

    def test_unphysical_parameter(self):
        for p in (F(-1, 2), F(101, 100)):
            self.assertRaises(ValueError, states.werner, p)
        self.assertRaises(TypeError, states.werner, True)

    def test_witness_on_complex_product(self):
        w = states.werner(F(2, 3))["witness"]
        self.assertEqual(pt(w, 2, 2), pure((1, 0, 0, 1)))
        product = pure((1, 2*I, I, -2))
        self.assertEqual(trace(mul(w, product)), Q(F(9, 20)))

    def test_horodecki_ranks_and_supports(self):
        cert = states.horodecki()
        self.assertEqual(cert["a"], F(3, 5))
        self.assertEqual(cert["rho"][6][8], Q(F(2, 29)))
        self.assertEqual(cert["pt"], pt(cert["rho"], 3, 3))
        self.assertEqual(cert["ranks"], (7, 6))
        proof = cert["range"]
        self.assertEqual(proof["support_pairs"], 49)
        self.assertEqual(sum(proof["excluded"].values()), 49)
        self.assertEqual(proof["derived"]["p"], {"EFc": 1})
        self.assertEqual(proof["derived"]["q"], {"ADc": 2, "CDc": -3, "CFa": 4})

    def test_range_fails_on_full_rank_ppt_state(self):
        mixed = scale(F(1, 9), eye(9))
        self.assertEqual(pt(mixed, 3, 3), mixed)
        real = [[z.real() for z in row] for row in mixed]
        self.assertRaisesRegex(ValueError, "kernel", prove_range, real, real)

    def test_range_requires_correct_partial_transpose(self):
        real = [[z.real() for z in row] for row in states.horodecki()["rho"]]
        self.assertRaisesRegex(ValueError, "partial transpose", prove_range, real, real)

    def test_range_rejects_shape_type_and_trace(self):
        cert = states.horodecki()
        rho, t = ([[z.real() for z in row] for row in cert[key]]
                  for key in ("rho", "pt"))
        self.assertRaises(ValueError, prove_range, rho[:-1], t)
        self.assertRaises(ValueError, prove_range, rho, [row[:-1] for row in t])
        for zero in (False, 0.0, ZERO):
            rho[0][1] = zero
            self.assertRaises(ValueError, prove_range, rho, t)
        rho[0][1] = 0
        rho[0][0] += 1
        self.assertRaises(ValueError, prove_range, rho, t)


class Cloning(unittest.TestCase):
    def test_plus_ray(self):
        cert = states.cloning((1, 0), (1, 1))
        self.assertEqual((cert["s"], cert["copies"], cert["residual"]),
                         (F(1, 2), F(1, 4), F(1, 4)))
        self.assertTrue(cert["obstructed"])

    def test_complex_unit_rays(self):
        cert = states.cloning((1, 0), (3*I/5, F(4, 5)))
        self.assertEqual(cert["amplitude_residual"], Q(F(9, 25), F(3, 5)))
        self.assertEqual(cert["residual"], F(144, 625))

    def test_ray_exceptions(self):
        for y, squared in (((I, -1), 1), ((1, -I), 0)):
            cert = states.cloning((1, I), y)
            self.assertEqual(cert["s"], squared)
            self.assertFalse(cert["obstructed"])
            self.assertEqual(cert["residual"], 0)

    def test_invalid_rays(self):
        self.assertRaises(ValueError, states.cloning, (0, 0), (1, I))
        self.assertRaises(ValueError, states.cloning, (1,), (1, I))


class DataProcessing(unittest.TestCase):
    def test_non_tp_map_preserving_both_probe_traces(self):
        # Both probes have zero X expectation, so I + X hides the defect.
        ks = tuple(scale(Q(1, 1)/2, matrix(a)) for a in
                   ([[1, 1], [0, 0]], [[0, 0], [1, 1]]))
        self.assertEqual(channels.completeness(ks), add(eye(2), channels.X))
        for rho in processing.processing((eye(2),))["inputs"]:
            self.assertEqual(channels.apply(ks, rho), scale(F(1, 2), eye(2)))
        self.assertRaises(ValueError, processing.processing, ks)

    def test_distances_and_entropy(self):
        diagonal, imaginary = F(1, 16), F(9, 100)
        before = diagonal + imaginary
        targets = {
            "depolarizing": before/4, "dephasing": diagonal,
            "bit-flip": before * F(7, 25)**2,
            "phase-flip": diagonal + imaginary * F(7, 25)**2,
            "amplitude-damping": diagonal * F(16, 25)**2 + imaginary * F(4, 5)**2,
            "werner-holevo": before/9,
            "pauli": diagonal * F(81, 121)**2 + imaginary * F(87, 121)**2,
            "phase-gate": before,
        }
        for name, ks in channels.examples().items():
            with self.subTest(channel=name):
                cert = processing.processing(ks)
                source = 4*before/9 if name == "werner-holevo" else before
                self.assertEqual(cert["trace_distance_squared"], (source, targets[name]))
                self.assertEqual(cert["entropy_gap"]["strict"], name != "phase-gate")
                for key in ("entropy_in", "entropy_out"):
                    self.assertEqual(sum(c for c, _ in cert[key]), 1)
                    self.assertTrue(all(c >= 0 and r > 0 for c, r in cert[key]))

    def test_rational_complex_spectrum(self):
        rho = matrix([[F(1, 2), -I/4], [I/4, F(1, 2)]])
        self.assertEqual(processing.spectral(rho),
                         [(F(3, 4), pure((1, I))), (F(1, 4), pure((1, -I)))])
        self.assertEqual(processing.spectral(scale(F(1, 2), eye(2))),
                         [(F(1, 2), eye(2))])

    def test_outside_spectral_domain(self):
        irrational = scale(F(1, 4), matrix([[3, 1], [1, 1]]))
        coupled = scale(F(1, 6), matrix([[2, 0, 1], [0, 2, 0], [1, 0, 2]]))
        for a in (irrational, coupled, eye(4), pure((1, I)), unit(2, 0, 1)):
            self.assertRaises(ValueError, processing.spectral, a)

    def test_restricted_trace_distance(self):
        distance = processing.trace_distance2
        self.assertRaises(ValueError, distance, eye(2), unit(2, 0, 0))
        self.assertRaises(ValueError, distance, unit(2, 0, 1), unit(2, 1, 0))
        self.assertRaises(ValueError, distance, unit(3, 0, 0), unit(3, 2, 2))

    def test_log_coefficients_and_equality(self):
        terms = ((F(1, 2), F(4)), (F(-1, 3), F(8)))
        self.assertEqual(processing.compare_logs(iter(terms)),
                         {"multiplier": 6, "strict": False})
        larger = terms + ((F(1, 7), F(2)),)
        self.assertEqual(processing.compare_logs(larger), {"multiplier": 42, "strict": True})

    def test_integer_log_ratio_precision(self):
        n = 2**54
        terms = ((F(-1), n+1), (F(1), n))
        self.assertRaises(ValueError, processing.compare_logs, terms)
        self.assertTrue(processing.compare_logs(((-1, n), (1, n+1)))["strict"])

    def test_log_rejections(self):
        for bad in (0, -1):
            self.assertRaises(ValueError, processing.compare_logs, ((1, bad),))
        for bad in (1.0, True):
            self.assertRaises(TypeError, processing.compare_logs, ((bad, 2),))
            self.assertRaises(TypeError, processing.compare_logs, ((1, bad),))
        self.assertRaises(ValueError, processing.compare_logs, ((2_000_001, 2),))


class BoundaryContrasts(unittest.TestCase):
    def test_drift(self):
        for kind, minimum in (("ppt", F(-3, 4*10**11)), ("choi", F(-1, 10**14))):
            with self.subTest(kind=kind):
                cert = drift.drift(kind)
                self.assertEqual(cert["minimum"], minimum)
                self.assertRaises(NotPSD, ldl, cert["matrix"])
                if kind == "choi":
                    self.assertEqual(trace_b(cert["matrix"], 2, 2), eye(2))
                demo = cert["demo"]
                self.assertEqual(demo["exact_changed_pivot"],
                                 demo["t"]**2 * cert["obstruction"]["pivot"])
                self.assertLess(demo["exact_changed_pivot"], 0)
                self.assertGreater(float.fromhex(demo["binary64_changed_pivot_hex"]), 0)
                estimate = float.fromhex(demo["binary64_min_hex"])
                self.assertTrue(-float(demo["tolerance"]) <= estimate < 0)

    def test_unknown_demonstration(self):
        self.assertRaises(ValueError, drift.drift, "unknown")


if __name__ == "__main__":
    unittest.main()
