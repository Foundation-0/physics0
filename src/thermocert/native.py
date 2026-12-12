"""Checked Python bindings for the C stencil. Grids are contiguous int32 arrays."""

import ctypes as ct
from pathlib import Path

NAMES = ("scalar", "avx2", "avx512f")
ERRORS = {
    -1: "invalid size, pointer or overlap", -2: "unsupported instruction set",
    -3: "out of range", -4: "conserved total changed", -5: "entropy decreased",
    -6: "incorrect local update",
}
_I = ct.c_int
_P = ct.POINTER(ct.c_int32)
_DELTAS = ct.c_int64 * 3
_ROOT = Path(__file__).resolve().parents[2]


def buffers(n, initial=None):
    if type(n) is not int or not 1 <= n <= 2**22:
        raise ValueError("cell count out of range")
    grid = ct.c_int32 * n
    if initial is None:
        return grid(), grid()
    u, v = initial
    if len(u) != n or len(v) != n:
        raise ValueError("incorrect number of cells")
    for a, b in zip(u, v):
        if (type(a) is not int or type(b) is not int or
                max(abs(a), abs(b)) > 2**31 - 1):
            raise ValueError("invalid integer field")
    return grid(*u), grid(*v)


class Kernel:
    def __init__(self, filename="stencil.so"):
        lib = ct.CDLL(str(_ROOT / "build" / filename))
        lib.tc_supported.argtypes = [_I]
        lib.tc_step.argtypes = [_I, _I, _I, _P, _P, _P, _P]
        for f in (lib.tc_check_step, lib.tc_verify):
            f.argtypes = [_I, _I, _P, _P, _P, _P, ct.POINTER(ct.c_int64)]
        self.lib = lib
        self.supported = tuple(i for i in range(len(NAMES)) if lib.tc_supported(i))

    @staticmethod
    def _validate(w, h, u, v, s, t):
        if (type(w) is not int or type(h) is not int or
                min(w, h) < 1 or w * h > 2**22):
            raise ValueError("invalid dimensions")
        grid = ct.c_int32 * (w * h)
        if any(type(z) is not grid or ct.addressof(z) % ct.alignment(ct.c_int32)
               for z in (u, v, s, t)):
            raise ValueError("expected matching int32 buffers")

    def step(self, isa, w, h, current, output):
        arrays = (*current, *output)
        self._validate(w, h, *arrays)
        if type(isa) is not int or isa not in self.supported:
            raise ValueError("unsupported instruction set")
        rc = self.lib.tc_step(isa, w, h, *arrays)
        if rc:
            raise ValueError(ERRORS[rc])

    def verify(self, w, h, current, output, *, local=True):
        arrays = (*current, *output)
        self._validate(w, h, *arrays)
        delta = _DELTAS()
        f = self.lib.tc_check_step if local else self.lib.tc_verify
        rc = f(w, h, *arrays, delta)
        if rc:
            raise ValueError(ERRORS[rc])
        return tuple(delta)


class Relations:
    """Pass strings only. All rational parsing and identities run in C."""

    def __init__(self):
        lib = ct.CDLL(str(_ROOT / "build" / "relations.so"))
        self.check = lib.tc_relations
        strings = ct.POINTER(ct.c_char_p)
        self.check.argtypes = [ct.c_char_p, ct.c_size_t, strings, strings]
        self.check.restype = ct.c_int

    def accepts(self, obj):
        """Check the physical relations of an already schema-checked record."""
        pairs = [(f"{prefix}.{key}", value)
                 for prefix, section in (("in", "inputs"), ("out", "certificate"))
                 for key, value in obj[section].items()]
        n = len(pairs)
        vector = ct.c_char_p * n
        names = vector(*(name.encode("ascii") for name, _ in pairs))
        values = vector(*(value.encode("ascii") for _, value in pairs))
        return self.check(obj["kind"].encode("ascii"), n, names, values) == 1
