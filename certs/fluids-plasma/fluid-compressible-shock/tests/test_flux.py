"""Bit-for-bit comparison of native kernels against independent integer arithmetic."""

from array import array
from pathlib import Path
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests")]
from native import binary
from flux import Q, evolve


def initial(model, n):
    """Deterministic profiles with both signed velocities and discontinuities."""
    if model == "burgers":
        return ([((i * 4931) % Q) - Q // 2 + (-1 if i < n // 2 else 1) * Q
                 for i in range(n)],)
    return (
        [Q + Q // 4 + (i * 577) % (Q // 2) for i in range(n)],
        [(i * 1531) % (Q // 3) - Q // 6 for i in range(n)],
        [Q + (i * 919) % (Q // 4) for i in range(n)],
    )


def packed(state):
    return b"".join(array("q", component).tobytes() for component in state)


def kernels():
    return subprocess.check_output([binary("flux"), "list"], text=True).splitlines()


def execute(isa, state, steps, boundary="periodic", repeats=1, check=True):
    model = "burgers" if len(state) == 1 else "euler"
    return subprocess.run(
        [binary("flux"), isa, model, boundary, str(len(state[0])), str(steps), str(repeats)],
        input=packed(state), capture_output=True, check=check,
    )


class FluxTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.paths = kernels()

    def compare(self, state, checkpoints, boundary="periodic"):
        expected = state
        prev = 0
        for t in checkpoints:
            expected = evolve(expected, t - prev, boundary)
            prev = t
            self.assertEqual(tuple(map(sum, expected)), tuple(map(sum, state)))
            reference = packed(expected)
            for isa in self.paths:
                with self.subTest(isa=isa, fields=len(state), n=len(state[0]), t=t):
                    out = execute(isa, state, t, boundary)
                    self.assertEqual(out.stderr, b"")
                    self.assertTrue(out.stdout == reference, "field mismatch")

    def test_native_trajectories(self):
        self.assertIn("scalar", self.paths)
        self.assertEqual(len(set(self.paths)), len(self.paths))
        self.assertTrue(set(self.paths) <= {"scalar", "avx2", "avx512f"})
        subprocess.run([binary("flux"), "selftest"], check=True)

    def test_long_periodic_runs(self):
        for model in ("burgers", "euler"):
            field = initial(model, 2053)
            self.compare(field, (1, 31, 512, 1024, 2048))

    def test_auto_dispatch(self):
        state = initial("euler", 37)
        self.assertEqual(execute("auto", state, 43).stdout, packed(evolve(state, 43)))

    def test_tails_and_boundaries(self):
        for n in (1, 2, 3, 4, 7, 8, 9, 14, 15, 16, 17):
            for model in ("burgers", "euler"):
                state = initial(model, n)
                for boundary in ("periodic", "zero"):
                    self.compare(state, (3,), boundary)

    def test_reciprocal_grid(self):
        # Visit every density, including quotients exactly on integer edges.
        rho = list(range(Q, 2 * Q + 1))
        energy = [Q + r % 257 for r in rho]
        for sign in (-1, 1):
            self.compare((rho, [sign * (r // 2) for r in rho], energy), (1,))

    def test_extreme_valid_states(self):
        for sign in (-1, 1):
            self.compare(([sign * 4 * Q] * 19,), (5,))
            for r in (Q, Q + 1, 2 * Q):
                for m in (sign, sign * r):
                    for e in (m * m // (2 * r) + 1, 2 * Q):
                        self.compare(([r] * 19, [m] * 19, [e] * 19), (5,))

    def test_reject_invalid_state(self):
        cases = [
            ([4 * Q + 1],), ([-(1 << 63)],), ([(1 << 63) - 1],),
            ([Q - 1], [0], [1]), ([2 * Q + 1], [0], [Q]),
            ([Q], [Q], [Q // 2]), ([Q], [-Q - 1], [Q]),
            ([Q], [0], [2 * Q + 1]), ([Q], [1 << 62], [1 << 62]),
        ]
        for state in cases:
            with self.assertRaises(ValueError):
                evolve(state, 1)
            for isa in self.paths:
                proc = execute(isa, state, 1, check=False)
                self.assertEqual(proc.returncode, 1)
                self.assertEqual(proc.stdout, b"")

    def test_reject_invalid_output(self):
        # A prescribed zero boundary flux can drain cells outside the domain.
        for n in (2, 8, 11):
            state = ([Q] * n, [Q // 2] * n, [Q] * n)
            with self.assertRaises(ValueError):
                evolve(state, 1, "zero")
            for isa in self.paths:
                proc = execute(isa, state, 1, "zero", check=False)
                self.assertEqual(proc.returncode, 1)
                self.assertIn(b"step 1", proc.stderr)
                self.assertEqual(proc.stdout, b"")

    def test_reject_protocol_errors(self):
        for args, payload in [
            (["missing", "burgers", "zero", "1", "1"], bytes(8)),
            (["auto", "burgers", "zero", "0", "1"], b""),
            (["auto", "euler", "zero", "1", "1"], bytes(23)),
            (["auto", "euler", "zero", "1", "1"], bytes(25)),
            (["auto", "euler", "zero", "999999999999999999999", "1"], b""),
        ]:
            proc = subprocess.run([binary("flux"), *args], input=payload, capture_output=True)
            self.assertEqual(proc.returncode, 1)
            self.assertEqual(proc.stdout, b"")

    def test_oracle_contract(self):
        for state in ((), ([],), ([True],), ([1.0],), ([1], [2]), ([Q], [], [Q])):
            with self.assertRaises(ValueError):
                evolve(state, 1)
        with self.assertRaises(ValueError):
            evolve(([Q],), -1)
        with self.assertRaises(ValueError):
            evolve(([Q],), 1, "invalid")


if __name__ == "__main__":
    unittest.main()
