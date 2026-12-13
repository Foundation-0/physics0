"""Compare every available native path to exact rational transfer matrices."""

import ctypes as ct
import unittest
from collections import Counter
from fractions import Fraction
from itertools import chain
from math import prod
from pathlib import Path


class Pair(ct.Structure):
    _fields_ = [(k, ct.c_int32) for k in ("p", "q")]


class Layer(ct.Structure):
    _fields_ = [(k, ct.c_int32) for k in ("first", "count", "den")]


class ABCD(ct.Structure):
    _fields_ = [(k, ct.c_int32) for k in ("a", "b", "c", "d", "den")]


ISA = ("auto", "scalar", "avx2", "avx512f")
OK, INVALID, OVERFLOW, UNSUPPORTED = range(4)
MAX_I64 = 2**63 - 1
BATCHES = (1, 3, 4, 5, 7, 8, 9, 15, 16, 17, 33)


def library():
    lib = ct.CDLL(str(Path(__file__).resolve().parents[1] / "build/liboptics.so"))
    size = ct.c_size_t
    i64p = ct.POINTER(ct.c_int64)
    lib.qo_supported.argtypes = [ct.c_int]
    lib.qo_dispatch.argtypes = []
    lib.qo_mesh.argtypes = [
        ct.c_int, i64p, size, size, ct.POINTER(Layer), size, ct.POINTER(Pair), size, i64p
    ]
    lib.qo_cavity.argtypes = [ct.c_int, i64p, size, ct.POINTER(ABCD), size, i64p]
    return lib


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def multiply(left, right):
    columns = tuple(zip(*right))
    return [[sum(a * b for a, b in zip(row, col)) for col in columns] for row in left]


def power(matrix, n):
    """Exponentiation by squaring for an ABCD map acting on column vectors."""
    if n == 0:
        return identity(2)
    half = power(matrix, n // 2)
    square = multiply(half, half)
    return multiply(square, matrix) if n % 2 else square


def transfer(modes, stages):
    # Build the transfer matrix from the output end by right multiplication.
    u = identity(modes)
    for first, den, rotations in reversed(stages):
        for index, (p, q) in enumerate(rotations):
            j = first + 2 * index
            r, t = Fraction(p, den), Fraction(q, den)
            for row in u:
                x, y = row[j : j + 2]
                row[j], row[j + 1] = r * x - t * y, t * x + r * y
    return u


def schedule(modes, triangular):
    # Reck elimination groups disjoint rotations along each diagonal.
    depth = 2 * modes - 3 if triangular or modes == 2 else modes
    stages = []
    choices = ((3, 4), (-4, 3), (3, -4), (-4, -3))
    for step in range(depth):
        first = abs(modes - 2 - step) if triangular else step % 2
        pairs = [choices[(step + i) % 4] for i in range((modes - first) // 2)]
        stages.append((first, 5, pairs))
    return stages


def samples(modes, batch, high=0):
    def sample(i, j):
        low = (101 * i + 31 * j**3 + 17 * i * j**2 + 11) % 1024
        return (-1 if (i * j + i + j) % 3 else 1) * (high + low)

    return [[sample(i, j) for j in range(batch)] for i in range(modes)]


class KernelParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lib = library()
        cls.paths = [i for i in range(len(ISA)) if cls.lib.qo_supported(i)]
        cls.counts = Counter()

    def compare(self, kernel, inputs, expected, scale, args):
        flat = list(chain.from_iterable(inputs))
        target = list(chain.from_iterable(expected))
        for isa in self.paths:
            with self.subTest(isa=ISA[isa]):
                data = (ct.c_int64 * len(flat))(*flat)
                factor = ct.c_int64(-1)
                self.assertEqual(kernel(isa, data, *args, ct.byref(factor)), OK)
                self.assertEqual(factor.value, scale)
                self.assertEqual(list(data), target)
        self.counts["values"] += len(flat)

    def mesh(self, inputs, stages):
        modes, batch = len(inputs), len(inputs[0])
        u = transfer(modes, stages)
        self.assertEqual(multiply(u, zip(*u)), identity(modes))
        scale = prod(den for _, den, _ in stages)
        expected = multiply(u, inputs)
        for x, y in zip(zip(*inputs), zip(*expected)):
            self.assertEqual(sum(v * v for v in x), sum(v * v for v in y))
        numerators = [[x * scale for x in row] for row in expected]
        layers = [Layer(i, len(rot), den) for i, den, rot in stages]
        pairs = [Pair(*pair) for _, _, rot in stages for pair in rot]
        args = (modes, batch, (Layer * len(layers))(*layers), len(layers),
                (Pair * len(pairs))(*pairs), len(pairs))
        self.compare(self.lib.qo_mesh, inputs, numerators, scale, args)
        self.counts["mesh"] += 1

    def cavity(self, inputs, coefficients, trips):
        a, b, c, d, den = coefficients
        matrix = [[Fraction(x, den) for x in row] for row in ((a, b), (c, d))]
        expected = multiply(power(matrix, trips), inputs)

        def invariants(rows):
            rays = list(zip(*rows))
            # Q(v) = den * det(v, Mv) and the areas of adjacent ray pairs.
            q = [c * x * x + (d - a) * x * y - b * y * y for x, y in rays]
            areas = [x * w - y * z for (x, y), (z, w) in zip(rays, rays[1:])]
            return q, areas

        self.assertEqual(invariants(expected), invariants(inputs))
        scale = den**trips
        numerators = [[x * scale for x in row] for row in expected]
        args = (len(inputs[0]), ct.byref(ABCD(*coefficients)), trips)
        self.compare(self.lib.qo_cavity, inputs, numerators, scale, args)
        self.counts["cavity"] += 1

    def test_dispatch(self):
        self.assertIn(0, self.paths)
        self.assertIn(1, self.paths)
        self.assertEqual(self.lib.qo_dispatch(), max(self.paths))
        for isa in (-1, len(ISA)):
            self.assertFalse(self.lib.qo_supported(isa))
        for isa in set(range(len(ISA))) - set(self.paths):
            self.reject(self.lib.qo_cavity, (2, ABCD(1, 0, 0, 1, 1), 1),
                        status=UNSUPPORTED, paths=[isa])

    def test_rectangular_and_triangular(self):
        for triangular in (False, True):
            modes_list = range(2, 11) if triangular else (2, 3, 4, 5, 7, 8, 11, 16, 17)
            for modes in modes_list:
                stages = schedule(modes, triangular)
                count = sum(len(rot) for _, _, rot in stages)
                self.assertEqual(count, modes * (modes - 1) // 2)
                for batch in BATCHES:
                    with self.subTest(triangular=triangular, modes=modes, batch=batch):
                        self.mesh(samples(modes, batch), stages)

    def test_idle_modes_and_mixed_denominators(self):
        stages = [
            (1, 13, [(5, -12), (12, 5)]),
            (2, 17, [(8, 15), (15, -8)]),
            (0, 25, [(-7, 24), (20, 15), (0, -25)]),
            (4, 5, [(3, 4)]),
            (1, 65, [(16, 63), (-33, 56), (65, 0)]),
        ]
        self.mesh(samples(7, 19, high=2**37), stages)
        self.mesh(identity(7), stages)

    def test_complex_mach_zehnder(self):
        # Slots are Re0, Re1, Im0, Im1. Route Im0 next to Re0, rotate
        # by i, then undo the signed swap before the inverse splitter.
        stages = [
            (0, 5, [(3, 4), (3, 4)]),
            (1, 1, [(0, 1)]),
            (0, 1, [(0, -1)]),
            (1, 1, [(0, -1)]),
            (0, 5, [(3, -4), (3, -4)]),
        ]
        u = transfer(4, stages)
        self.assertEqual([[25*x for x in row] for row in u], [
            [16, -12, -9, -12], [-12, 9, -12, -16],
            [9, 12, 16, -12], [12, 16, -12, 9],
        ])
        self.assertEqual(u[0][0]**2 + u[2][0]**2, Fraction(337, 625))
        self.mesh(samples(4, 17, high=2**40), stages)

    def test_round_trips(self):
        matrices = (
            (-1, 0, 0, -1, 1),   # confocal
            (1, 2, 0, 1, 1),     # planar
            (-3, -4, 4, 5, 1),   # concentric
            (1, 2, -2, -3, 1),   # hemispherical
            (3, 4, -4, 3, 5), (7, 3, -5, 7, 8),
            (2, 1, 1, 1, 1), (-3, 2, 1, -1, 1),
        )
        for matrix in matrices:
            for trips in (1, 2, 3, 7, 11):
                for batch in BATCHES:
                    with self.subTest(matrix=matrix, trips=trips, batch=batch):
                        self.cavity(samples(2, batch), matrix, trips)

    def test_zero_depth_and_max_trips(self):
        self.mesh(samples(5, 9), [])
        self.cavity(samples(2, 8), (3, 4, -4, 3, 5), 0)
        self.cavity(samples(2, 8), (0, -1, 1, 0, 1), 65536)

    def test_signed_products(self):
        # Hit the exact row-sum bound in both signs, including vector tails.
        for p, q, den in ((3, 4, 5), (-1_200_000_000, 1_600_000_000, 2_000_000_000)):
            limit = MAX_I64 // (abs(p) + abs(q))
            a = [limit, -limit, limit, -limit, 0, 1, -1, limit - 1, -limit]
            b = [limit, -limit, -limit, limit, -1, 0, 1, -limit + 1, -limit]
            self.mesh([a, b], [(0, den, [(p, q)])])
            self.cavity([a, b], (p, q, -q, p, den), 1)
        self.cavity(samples(2, 17, high=2**40), (7, 3, -5, 7, 8), 4)

    def test_lane_boundaries(self):
        # Stress low-word sign changes, carries, and the endpoints of the range proof.
        edge = [2**31 - 1, 2**31, 2**31 + 1, 2**32 - 2, 2**32, MAX_I64]
        lane = edge + [-x for x in edge] + [0]
        self.mesh([lane, lane[::-1]], [(0, 1, [(0, -1)])])
        self.cavity([lane, lane[::-1]], (0, 1, -1, 0, 1), 3)
        shear = [x for x in lane if abs(x) <= 2**32 - 2]
        self.cavity([shear, shear[::-1]], (1, -2**31, 0, 1, 1), 1)

    def reject(self, kernel, args, status=INVALID, values=(1, 2, 3, 4), paths=None):
        for isa in self.paths if paths is None else paths:
            data = (ct.c_int64 * len(values))(*values)
            scale = ct.c_int64(512)
            self.assertEqual(kernel(isa, data, *args, ct.byref(scale)), status)
            self.assertEqual(tuple(data), values)
            self.assertEqual(scale.value, 512)

    def test_invalid_mesh(self):
        layer = Layer(0, 1, 5)
        pair = Pair(3, 4)
        for bad in (Layer(-1, 1, 5), Layer(1, 1, 5), Layer(0, 0, 5),
                    Layer(0, 1, -5), Layer(0, 1, 0), None):
            self.reject(self.lib.qo_mesh, (2, 2, bad, 1, pair, 1))
        for bad in (Pair(3, -3), Pair(-2**31, -2**31), None):
            self.reject(self.lib.qo_mesh, (2, 2, layer, 1, bad, 1))
        self.reject(self.lib.qo_mesh, (2, 2, layer, 1, pair, 0))
        self.reject(self.lib.qo_mesh, (2, 0, layer, 1, pair, 1))

    def test_invalid_cavity(self):
        for bad in (ABCD(1, 1, 1, 1, 1), ABCD(1, 0, 0, -1, 1), ABCD(0, 0, 0, 0, 0),
                    ABCD(1, 0, 0, 1, -1), ABCD(3, 4, -4, 3, 6), None):
            self.reject(self.lib.qo_cavity, (2, bad, 1))
        self.reject(self.lib.qo_cavity, (2, ABCD(1, 0, 0, 1, 1), 65537))

    def test_overflow(self):
        for x in (MAX_I64 // 7 + 1, -(MAX_I64 // 7 + 1), -2**63):
            self.reject(self.lib.qo_mesh, (2, 2, Layer(0, 1, 5), 1, Pair(3, 4), 1),
                        OVERFLOW, (0, 0, 0, x))
            self.reject(self.lib.qo_cavity, (2, ABCD(3, 4, -4, 3, 5), 1),
                        OVERFLOW, (0, 0, 0, x))
        # Even zero vectors cannot rescue an unrepresentable output scale.
        self.reject(self.lib.qo_cavity, (2, ABCD(2, 0, 0, 2, 2), 63), OVERFLOW, (0,) * 4)


if __name__ == "__main__":
    suite = unittest.main(exit=False)
    if not suite.result.wasSuccessful():
        raise SystemExit(1)
    counts = KernelParity.counts
    paths = ", ".join(ISA[i] for i in KernelParity.paths)
    print(f"Per path ({paths})  mesh={counts['mesh']} cavity={counts['cavity']} "
          f"int64 outputs={counts['values']} differing bits=0")
