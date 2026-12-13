"""Compare every cell after every update, including periodic seams and vector tails."""

import ctypes as ct
import sys
import unittest
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from thermocert import native, oracle

SIZES = ((1, 1), (1, 9), (11, 1), (2, 2), (3, 5), (7, 3), (8, 4), (9, 7),
         (10, 5), (15, 8), (16, 7), (17, 9), (18, 11), (31, 19), (32, 15),
         (33, 3), (34, 8), (63, 41), (67, 37), (128, 65))
STEPS = 12


class Stencil(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.k = native.Kernel()

    def test_rollouts(self):
        for w, h in SIZES:
            exact = oracle.initial(w, h)
            paths = {i: (native.buffers(w*h, exact), native.buffers(w*h))
                     for i in self.k.supported}
            initial = last = oracle.totals(*exact)
            for tick in range(STEPS):
                exact = oracle.step(w, h, *exact)
                now = oracle.totals(*exact)
                self.assertEqual(now[:2], initial[:2])
                self.assertGreaterEqual(now[2], last[2])
                for isa, (before, after) in paths.items():
                    with self.subTest(isa=native.NAMES[isa], w=w, h=h, tick=tick):
                        self.k.step(isa, w, h, before, after)
                        self.assertEqual((list(after[0]), list(after[1])), exact)
                        self.assertEqual(self.k.verify(w, h, before, after),
                                         (0, 0, now[2] - last[2]))
                        paths[isa] = after, before
                last = now

    def test_hand_computed_edge(self):
        # Two equal periodic links between the two cells and two self-links.
        start = ([64, 0], [0, 0])
        end = ([52, 12], [-4, 4])
        self.assertEqual(oracle.step(2, 1, *start), end)
        self.assertEqual(oracle.totals(*end, Fraction(1, 8)), (8, 0, -45))
        for isa in self.k.supported:
            result = native.buffers(2)
            self.k.step(isa, 2, 1, native.buffers(2, start), result)
            self.assertEqual(tuple(map(list, result)), end)

    def test_extremes_and_rounding(self):
        limit = 2**20 - 1
        values = [-limit, -33, -32, -31, -17, -16, -15, -1, 0, 1,
                  15, 16, 17, 31, 32, 33, limit]
        w, h = 51, 3
        initial = (values * 6 + [0] * w, [0] * (2*w) + values[::-1] * 3)
        expected = oracle.step(w, h, *initial)
        for isa in self.k.supported:
            before, after = native.buffers(w*h, initial), native.buffers(w*h)
            self.k.step(isa, w, h, before, after)
            self.assertEqual(tuple(map(list, after)), expected)
            self.k.verify(w, h, before, after)

    def test_global_and_local_forgery(self):
        start = native.buffers(2, ([64, 0], [0, 0]))
        for message, fake in (("total", ([64, 1], [0, 0])),
                              ("total", ([64, 0], [0, 1])),
                              ("entropy", ([65, -1], [0, 0])),
                              ("local", ([12, 52], [4, -4]))):
            with self.assertRaisesRegex(ValueError, message):
                self.k.verify(2, 1, start, native.buffers(2, fake))
        self.assertEqual(self.k.verify(2, 1, start, start, local=False), (0, 0, 0))

    def test_native_rejection(self):
        lib = self.k.lib
        pair = native.buffers(4)
        out = native.buffers(4)
        for isa in self.k.supported:
            self.assertEqual(lib.tc_step(isa, 2, 2, *pair, *pair), -1)
            self.assertEqual(lib.tc_step(isa, 2, 2, *pair, out[0], out[0]), -1)
            self.assertEqual(lib.tc_step(isa, 2, 2, None, pair[1], *out), -1)
            for w, h in ((0, 2), (-1, 2), (2**30, 2**30), (1, 2**22 + 1)):
                self.assertEqual(lib.tc_step(isa, w, h, *pair, *out), -1)
            for a, b in ((-2**31, 0), (1, 2**20 - 1), (2**31-1, 2**31-1)):
                pair[0][3], pair[1][3] = a, b
                self.assertEqual(lib.tc_step(isa, 2, 2, *pair, *out), -3)
                with self.assertRaisesRegex(ValueError, "range"):
                    self.k.verify(2, 2, out, pair)
            pair[0][3] = pair[1][3] = 0
        self.assertEqual(lib.tc_step(99, 2, 2, *pair, *out), -2)
        self.assertEqual(lib.tc_supported(-1), 0)
        self.assertEqual(lib.tc_verify(2, 2, *pair, *out, None), -1)

    def test_scalar_build(self):
        reduced = native.Kernel("scalar.so")
        self.assertEqual(reduced.supported, (0,))
        a, b = native.buffers(128, oracle.initial(32, 4)), native.buffers(128)
        for i in (1, 2):
            self.assertEqual(reduced.lib.tc_step(i, 32, 4, *a, *b), -2)
        reduced.step(0, 32, 4, a, b)
        self.assertEqual(tuple(map(list, b)), oracle.step(32, 4, *a))
        reduced.verify(32, 4, a, b)

    def test_exact_totals(self):
        self.assertEqual(oracle.totals(iter([3]), iter([4])), (3, 4, -25))
        with self.assertRaises(ValueError):
            oracle.totals([1.2], [2])

    def test_bindings(self):
        pair = native.buffers(4)
        with self.assertRaises(ValueError):
            self.k.step(0, 4, 4, pair, pair)
        with self.assertRaises(ValueError):
            self.k.verify(2, 2, pair, ((ct.c_int16 * 4)(), pair[0]))
        unaligned = (ct.c_int32 * 4).from_buffer(bytearray(17), 1)
        with self.assertRaises(ValueError):
            self.k.step(0, 2, 2, pair, (unaligned, pair[0]))
        with self.assertRaises(ValueError):
            native.buffers(1, ([2**32], [0]))
        with self.assertRaises(ValueError):
            oracle.step(1, 1, [1.0], [2])


if __name__ == "__main__":
    unittest.main()
