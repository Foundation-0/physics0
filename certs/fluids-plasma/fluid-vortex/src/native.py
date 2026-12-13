"""Raw C ABI for testing and timing. Callers own array length and alias checks."""

import ctypes as ct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ISAS = {0: "scalar", 1: "AVX2", 2: "AVX-512F"}
AUTO = -1
COORD_MAX = 2**30 - 1


def load(name="libfluid.so"):
    lib = ct.CDLL(str(ROOT / "build" / name))
    word, size = ct.c_int32, ct.c_size_t
    src, dst = ct.POINTER(word), ct.POINTER(ct.c_int64)
    mesh = [size, size, src, src]
    grid = [*mesh, dst, dst]
    pairs = [size, word, word, src, src, src, dst, dst, dst]
    for function, signature in (
        (lib.fv_supported, [ct.c_int]),
        (lib.fv_grid, [ct.c_int, *grid]),
        (lib.fv_verify_grid, grid),
        (lib.fv_stokes, [*mesh, size, size, size, size, dst]),
        (lib.fv_pairs, [ct.c_int, *pairs]),
        (lib.fv_verify_pairs, pairs),
    ):
        function.restype = ct.c_int
        function.argtypes = signature
    return lib


def inputs(*columns):
    n = len(columns[0])
    if any(len(c) != n or any(type(x) is not int or not -2**31 <= x < 2**31 for x in c)
           for c in columns):
        raise ValueError("expected equally sized int32 columns")
    return [(ct.c_int32 * n)(*c) for c in columns]


def outputs(n, count):
    return [(ct.c_int64 * n)() for _ in range(count)]
