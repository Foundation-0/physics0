"""Small binding for the C ABI. Arrays hold signed samples in native byte order."""

from ctypes import CDLL, POINTER, c_int, c_int32, c_int64, c_size_t, c_uint
from pathlib import Path
from subprocess import run

ISA = {1: "scalar", 2: "avx2", 4: "avx512f"}
ROOT = Path(__file__).resolve().parents[2]
DEFAULT_LIBRARY = ROOT / ".build" / "libyee.so"


def prepare():
    """Keep stand-alone tests and measurements usable in a fresh checkout."""
    run(["make", "-s", "all"], cwd=ROOT, check=True)


def buffers(state):
    if len(state) != 3:
        raise ValueError("expected Hx, Hy and Ez")
    for field in state:
        if any(v < -2147483648 or v > 2147483647 for v in field):
            raise OverflowError("sample outside int32")
    return tuple((c_int32 * len(field))(*field) for field in state)


class Kernel:
    def __init__(self, library=DEFAULT_LIBRARY):
        self.lib = CDLL(str(library))
        p = POINTER(c_int32)
        d = POINTER(c_int64)
        grid = [c_size_t, c_size_t]
        self.lib.yee_supported.argtypes = []
        self.lib.yee_supported.restype = c_uint
        self.lib.yee_run.argtypes = [c_uint, *grid, c_size_t, p, p, p]
        self.lib.yee_div.argtypes = [c_uint, *grid, p, p, d]
        self.lib.verify_step.argtypes = [*grid, p, p, p, p, p, p, d]
        for fn in (self.lib.yee_run, self.lib.yee_div, self.lib.verify_step):
            fn.restype = c_int
        flags = self.lib.yee_supported()
        self.paths = tuple(key for key in ISA if key & flags)

    @staticmethod
    def _validate(nx, ny, arrays):
        if (type(nx) is not int or type(ny) is not int or nx <= 0 or ny <= 0 or
                any(len(v) != nx * ny for v in arrays)):
            raise ValueError("inconsistent grid dimensions")

    def run(self, isa, nx, ny, steps, state):
        self._validate(nx, ny, state)
        if (type(steps) is not int or steps < 0 or c_size_t(steps).value != steps
                or isa not in self.paths or len(state) != 3):
            raise ValueError("invalid step count or unsupported path")
        status = self.lib.yee_run(isa, nx, ny, steps, *state)
        if status == 3:
            raise ArithmeticError("unrepresentable update, discard buffers")
        if status:
            raise ValueError(f"kernel status {status}")

    def divergence(self, isa, nx, ny, state):
        self._validate(nx, ny, state)
        if isa not in self.paths or len(state) != 3:
            raise ValueError("invalid state or unsupported path")
        out = (c_int64 * (nx*ny))()
        status = self.lib.yee_div(isa, nx, ny, *state[:2], out)
        if status:
            raise ValueError(f"divergence status {status}")
        return out

    def verify(self, nx, ny, before, after, divergence):
        self._validate(nx, ny, (*before, *after, divergence))
        return self.lib.verify_step(nx, ny, *before, *after, divergence) == 0
