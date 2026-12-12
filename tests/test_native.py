"""Cross-check every output word, tails, status codes and independent C checks."""

import ctypes as ct
from fractions import Fraction as Q
from math import lcm
from pathlib import Path
import random
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import mac
import native
import oracle
import vortices

WIDTHS = (1, 2, 3, 4, 5, 7, 8, 9, 10, 13, 16, 17, 18, 29, 32, 33, 65, 127)
SHAPES = [(w, h) for w in WIDTHS for h in (1, 2, 7, 16)] + [(257, 131)]
LENGTHS = (*range(1, 34), 63, 64, 65, 255, 518, 4097)
LOW, HIGH = -(2**31), 2**31 - 1
LIMIT = native.COORD_MAX


def setUpModule():
    if any(not (ROOT / "build" / f).exists() for f in ("libfluid.so", "libscalar.so")):
        subprocess.run(["make", "native"], cwd=ROOT, check=True, stdout=sys.stderr)


class NativeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lib = native.load()
        cls.isas = [i for i in (native.AUTO, *native.ISAS) if cls.lib.fv_supported(i)]

    def check_columns(self, destination, reference):
        for column, expected in zip(destination, reference, strict=True):
            self.assertEqual(bytes(column), bytes((ct.c_int64 * len(expected))(*expected)))

    def test_grid_and_boundary(self):
        rng = random.Random(297)
        for w, h in SHAPES:
            n = w * h
            u, v = [[rng.randint(LOW, HIGH) for _ in range(n)] for _ in range(2)]
            u[0], v[0], u[-1], v[-1] = LOW, HIGH, HIGH, LOW
            reference = oracle.grid(w, h, u, v)
            src = native.inputs(u, v)
            for isa in self.isas:
                with self.subTest(w=w, h=h, isa=isa):
                    dest = native.outputs(n, 2)
                    args = [w, h, *src, *dest]
                    self.assertEqual(self.lib.fv_grid(isa, *args), 0)
                    self.check_columns(dest, reference)
                    self.assertEqual(self.lib.fv_verify_grid(*args), 0)
                    for column in dest:
                        column[-1] ^= 1
                        self.assertEqual(self.lib.fv_verify_grid(*args), 4)
                        column[-1] ^= 1
            for x, y, a, b in [(0, 0, w, h), (w-1, h-1, 1, 1), (w-1, h-1, w//2+1, h//2+1)]:
                area = sum(reference[1][(y+j) % h * w + (x+i) % w]
                           for j in range(b) for i in range(a))
                value = ct.c_int64()
                self.assertEqual(self.lib.fv_stokes(w, h, *src, x, y, a, b, ct.byref(value)), 0)
                self.assertEqual(value.value, area)

    def test_pair_words(self):
        rng = random.Random(312)
        for n in LENGTHS:
            tx, ty = LIMIT, -LIMIT
            x, y = [[rng.randrange(-LIMIT, LIMIT) for _ in range(n)] for _ in range(2)]
            g = [rng.randint(LOW, HIGH) for _ in range(n)]
            x[0], y[0], g[0] = -LIMIT, LIMIT, LOW
            reference = oracle.pairs(tx, ty, x, y, g)
            src = native.inputs(x, y, g)
            for isa in self.isas:
                with self.subTest(n=n, isa=isa):
                    dest = native.outputs(n, 3)
                    args = [n, tx, ty, *src, *dest]
                    self.assertEqual(self.lib.fv_pairs(isa, *args), 0)
                    self.check_columns(dest, reference)
                    self.assertEqual(self.lib.fv_verify_pairs(*args), 0)
                    for column in dest:
                        column[n//2] ^= 1
                        self.assertEqual(self.lib.fv_verify_pairs(*args), 4)
                        column[n//2] ^= 1

    def test_fraction_velocity(self):
        # Aggregate interactions on the collapsing triangle and a longer cloud.
        for rows in ([[24, 0, 0], [40, 8, 0], [-15, 5, 7]],
                     [[i - 31, i, i*i - 2] for i in range(24)]):
            expected = vortices.invariants(rows)["velocities"]
            for i, (_, tx, ty) in enumerate(rows):
                g, x, y = zip(*(rows[:i] + rows[i+1:]))
                for isa in self.isas:
                    a, b, den = native.outputs(len(g), 3)
                    status = self.lib.fv_pairs(isa, len(g), tx, ty, *native.inputs(x, y, g),
                                               a, b, den)
                    self.assertEqual(status, 0)
                    velocity = tuple(sum(Q(m, d) for m, d in zip(c, den)) for c in (a, b))
                    self.assertEqual(velocity, expected[i])

    def test_scaled_mac_records(self):
        # Linearity lets the int32 stencil check large rational inputs in
        # signed base-2^30 digits, including the cancellation witness.
        radix = 2**30
        for case in mac.records():
            p, result = case["input"], case["result"]
            w, h = p["nx"], p["ny"]
            scale = lcm(*(x.denominator for x in p["u"] + p["v"]))
            values = [int(x * scale) for x in p["u"] + p["v"]]
            for isa in self.isas:
                summed = [0] * (2*w*h + 1)
                place = 1
                while place <= max(map(abs, values)):
                    digits = [(1 if x >= 0 else -1) * (abs(x) // place % radix) for x in values]
                    src = native.inputs(digits[:w*h], digits[w*h:])
                    div, curl = native.outputs(w*h, 2)
                    line = ct.c_int64()
                    self.assertEqual(self.lib.fv_grid(isa, w, h, *src, div, curl), 0)
                    self.assertEqual(self.lib.fv_stokes(w, h, *src, *p["rectangle"], ct.byref(line)), 0)
                    for i, value in enumerate([*div, *curl, line.value]):
                        summed[i] += place * value
                    place *= radix
                expected = [*result["divergence"], *result["vorticity"], result["circulation"]]
                self.assertEqual([Q(x, scale) for x in summed], expected)

    def test_scaled_vortex_records(self):
        checked = 0
        for case in vortices.records():
            if "vortices" not in case["input"]:
                continue
            rows = case["input"]["vortices"]
            pos = lcm(*(x.denominator for _, *point in rows for x in point))
            strength = lcm(*(g.denominator for g, _, _ in rows))
            scaled = [(int(g*strength), int(x*pos), int(y*pos)) for g, x, y in rows]
            if any(max(abs(x), abs(y)) > LIMIT for _, x, y in scaled):
                continue
            checked += 1
            for i, (_, tx, ty) in enumerate(scaled):
                g, x, y = zip(*(scaled[:i] + scaled[i+1:]))
                for isa in self.isas:
                    a, b, den = native.outputs(len(g), 3)
                    self.assertEqual(self.lib.fv_pairs(isa, len(g), tx, ty,
                                                      *native.inputs(x, y, g), a, b, den), 0)
                    velocity = tuple(Q(pos, strength) * sum(Q(m, d) for m, d in zip(c, den))
                                     for c in (a, b))
                    self.assertEqual(velocity, case["result"]["velocities"][i])
        self.assertEqual(checked, 9)  # The 2^53 impulse example is outside the C domain.

    def test_invalid_grid(self):
        args = [*native.inputs([1], [1]), *native.outputs(1, 2)]
        for w, h in ((0, 1), (2**31, 1), (2, -1), (1, 0)):
            self.assertEqual(self.lib.fv_grid(0, w, h, *args), 1)
            self.assertEqual(self.lib.fv_verify_grid(w, h, *args), 1)
        for i in range(4):
            broken = args.copy()
            broken[i] = None
            self.assertEqual(self.lib.fv_grid(0, 1, 1, *broken), 1)
        for bad in ((0, 0, 0, 1), (1, 0, 1, 1), (0, 0, 1, 2)):
            self.assertEqual(self.lib.fv_stokes(1, 1, *args[:2], *bad, args[2]), 1)

    def test_invalid_pairs(self):
        n = 19
        x, y, g = native.inputs([1]*n, [0]*n, [LOW]*n)
        args = [x, y, g, *native.outputs(n, 3)]
        for isa in self.isas:
            self.assertEqual(self.lib.fv_pairs(isa, n, HIGH, 0, *args), 1)
            self.assertEqual(self.lib.fv_pairs(isa, 0, 0, 0, *args), 1)
            for i in range(n):
                for value, code in ((0, 3), (-LIMIT-1, 1), (LIMIT+1, 1), (LOW, 1)):
                    x[i] = value
                    self.assertEqual(self.lib.fv_pairs(isa, n, 0, 0, *args), code)
                x[i] = 1
        x[0] = 0
        self.assertEqual(self.lib.fv_verify_pairs(n, 0, 0, *args), 3)
        with self.assertRaises(ValueError):
            native.inputs([2**31])
        with self.assertRaises(ValueError):
            oracle.pairs(1, 1, [1], [1], [1])

    def test_portable_build(self):
        lib = native.load("libscalar.so")
        self.assertIn(0, self.isas)
        self.assertIn(native.AUTO, self.isas)
        args = [*native.inputs([1, -1], [0, 2]), *native.outputs(2, 2)]
        self.assertEqual(lib.fv_grid(native.AUTO, 2, 1, *args), 0)
        self.assertEqual(list(args[2]), [-2, 2])
        for isa in (1, 2, 3, -2):
            self.assertEqual(lib.fv_supported(isa), 0)
            self.assertEqual(lib.fv_grid(isa, 2, 1, *args), 2)
            self.assertEqual(lib.fv_pairs(isa, 2, 1, 1, args[0], *args, native.outputs(2, 1)[0]), 2)


if __name__ == "__main__":
    unittest.main()
