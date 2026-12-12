"""Compare each compiled path against exact states at every time level."""

import sys
import unittest
from ctypes import c_size_t
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from maxwell import tmz, yee
from maxwell.native import Kernel, buffers, prepare


class StencilTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        prepare()
        cls.kernel = Kernel()
        cls.scalar = Kernel(ROOT / ".build" / "libscalar.so")

    def test_dispatch(self):
        self.assertEqual(self.scalar.paths, (1,))
        self.assertIn(1, self.kernel.paths)
        state = buffers(tmz.seed(5, 3, 1))
        for bad in (0, 2, 4, 3, 16):
            self.assertEqual(self.scalar.lib.yee_run(bad, 5, 3, 1, *state), 2)
        for bad in (0, 3, 8):
            self.assertEqual(self.kernel.lib.yee_run(bad, 5, 3, 1, *state), 2)
        for nx in (0, c_size_t(-1).value):
            self.assertEqual(self.kernel.lib.yee_run(1, nx, 3, 1, *state), 1)
        self.assertEqual(self.kernel.lib.yee_run(1, 5, 3, 1, None, *state[1:]), 1)
        self.assertEqual(self.kernel.lib.yee_run(1, 5, 3, 1, state[0], *state[:2]), 1)
        self.assertRaises(ValueError, self.kernel.run, 1, 1, 3, 1, state)
        self.assertRaises(ValueError, self.kernel.run, 1, 5, 3, -1, state)

    def test_rollouts(self):
        for row in tmz.records():
            w, h, steps = row["nx"], row["ny"], row["steps"]
            start = tmz.seed(w, h, steps)
            want = start
            for _ in range(steps):
                want = tmz.step(w, h, want)
            for kernel in (self.kernel, self.scalar):
                for isa in kernel.paths:
                    with self.subTest(nx=w, ny=h, path=isa):
                        state = buffers(start)
                        kernel.run(isa, w, h, 0, state)
                        self.assertEqual(tuple(map(list, state)), start)
                        kernel.run(isa, w, h, steps, state)
                        self.assertEqual(tuple(map(list, state)), want)

    def test_every_step(self):
        for row in tmz.records():
            w, h, steps = row["nx"], row["ny"], row["steps"]
            for perturbed in (False, True):
                expected = tmz.seed(w, h, steps, monopole=perturbed)
                native = {isa: buffers(expected) for isa in self.kernel.paths}
                initial = tmz.divergence(w, h, expected)
                for step in range(steps):
                    before = buffers(expected)
                    expected = tmz.step(w, h, expected)
                    self.assertEqual(tmz.divergence(w, h, expected), initial)
                    for isa, state in native.items():
                        with self.subTest(nx=w, ny=h, step=step, isa=isa):
                            self.kernel.run(isa, w, h, 1, state)
                            self.assertEqual(tuple(map(list, state)), expected)
                            div = self.kernel.divergence(isa, w, h, state)
                            self.assertEqual(list(div), initial)
                            self.assertTrue(self.kernel.verify(w, h, before, state, div))

    def test_fraction_embedding(self):
        # Embed TMz in a one-layer vector-valued Yee grid.
        nx, ny, steps = 11, 7, 5
        grid = yee.YeeGrid((nx, ny, 1))
        raw = tmz.seed(nx, ny, steps)
        scale = 4**steps
        e = tuple(Q(raw[2][j*nx+i] if a == 2 else 0, scale) for a, i, j, _ in grid.edges)
        b = tuple(Q(raw[a][j*nx+i] if a < 2 else 0, scale) for a, i, j, _ in grid.faces)
        for _ in range(steps):
            e, b = grid.step(e, b, Q(1, 2))
            raw = tmz.step(nx, ny, raw)
            self.assertEqual([scale*v for v in e],
                             [raw[2][j*nx+i] if a == 2 else 0 for a, i, j, _ in grid.edges])
            self.assertEqual([scale*v for v in b],
                             [raw[a][j*nx+i] if a < 2 else 0 for a, i, j, _ in grid.faces])

    def test_verifier_disagreements(self):
        start = tmz.seed(13, 7, 3)
        before = buffers(start)
        after = buffers(tmz.step(13, 7, start))
        d = self.kernel.divergence(1, 13, 7, after)
        self.assertTrue(self.kernel.verify(13, 7, before, after, d))
        for array in (*before, *after, d):
            for pos in (0, 4, 12, 75, 90):
                array[pos] ^= 1
                self.assertFalse(self.kernel.verify(13, 7, before, after, d))
                array[pos] ^= 1

    def test_combined_curl(self):
        pattern = [(x+y) % 2 for y in range(4) for x in range(18)]
        initial = pattern, pattern, [0]*72
        for isa in self.kernel.paths:
            state = buffers(initial)
            self.kernel.run(isa, 18, 4, 1, state)
            self.assertEqual(tuple(map(list, state)), initial)

    def test_extreme_divergence(self):
        lo, hi = -(2**31), 2**31-1
        for w in (9, 18, 33):
            xy = [hi if (i+j) % 2 else lo for j in range(2) for i in range(w)]
            raw = xy, xy, [0] * (2*w)
            want = tmz.divergence(w, 2, raw)
            self.assertEqual(max(want), 2*(hi-lo))
            for isa in self.kernel.paths:
                self.assertEqual(list(self.kernel.divergence(isa, w, 2, buffers(raw))), want)

    def test_overflow_and_half_units(self):
        for isa in self.kernel.paths:
            for index in (0, 1, 7, 8, 16, 17):
                for value, offset in ((1, 0), (2, 2**31-1), (-2, -2**31)):
                    state = buffers(([offset]*36, [0]*36, [0]*36))
                    state[2][index] = value
                    self.assertRaises(ArithmeticError, self.kernel.run, isa, 18, 2, 1, state)
                for offset, value in ((0, 1), (2**31 - 1, 2), (-2**31, -2)):
                    state = buffers(([0]*36, [0]*36, [offset]*36))
                    state[1][index] = value
                    self.assertRaises(ArithmeticError, self.kernel.run, isa, 18, 2, 1, state)
            for v in (2**31-1, -2**31):
                state = buffers(([v]*36, [v]*36, [v]*36))
                self.kernel.run(isa, 18, 2, 2, state)
                self.assertTrue(all(list(plane) == [v]*36 for plane in state))

    def test_oracle_domain(self):
        self.assertRaises(ArithmeticError, tmz.step, 2, 1, ([0, 0], [0, 0], [0, 1]))
        self.assertRaises(ValueError, tmz.step, 3, 1, ([0, 0], [0, 0], [0, 1]))
        self.assertRaises(ValueError, tmz.seed, -2, 1, 2)
        self.assertRaises(OverflowError, buffers, ([2**31], [0], [0]))


if __name__ == "__main__":
    unittest.main()
