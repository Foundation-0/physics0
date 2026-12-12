"""Check every available C kernel against an independent integer oracle."""

import argparse
import ctypes as ct
from fractions import Fraction
from operator import mul
from pathlib import Path
from random import Random
from resource import RUSAGE_SELF, getrusage
from statistics import median
import subprocess
import sys
from time import process_time_ns

I32, I64 = ct.c_int32, ct.c_int64
K_SCALE, RHO_SCALE = 1 << 8, 1 << 12
EXPECTED = RHO_SCALE * K_SCALE**2
PATHS = ("scalar", "AVX2", "AVX-512F")
SIZES = ((1, 2), (2, 2), (2, 4), (3, 3))


def bind():
    root = Path(__file__).resolve().parents[1]
    library = root / "build" / "libqcert.so"
    if not library.exists():
        subprocess.run(["make", "-s", "build/libqcert.so"], cwd=root, check=True)
    lib = ct.CDLL(str(library))
    p, q = ct.POINTER(I32), ct.POINTER(I64)
    lib.qc_supported.argtypes = [ct.c_int]
    lib.qc_apply.argtypes = [ct.c_int] * 4 + [p, p, q]
    lib.qc_pt.argtypes = [ct.c_int] * 4 + [q, q]
    lib.qc_trace.argtypes = [ct.c_int] * 3 + [q, I64]
    return lib


def check(got, expected, label):
    if got != expected:
        raise ValueError(f"{label}: got {got}, expected {expected}")


# Real block representation. Complex conjugate transpose becomes transpose.
def embed(matrix):
    return ([[x for x, y in row] + [-y for x, y in row] for row in matrix]
            + [[y for x, y in row] + [x for x, y in row] for row in matrix])


def recover(top):
    n = len(top)
    return [[(row[j], -row[n + j]) for j in range(n)] for row in top]


def dot_rows(left, right):
    """Return left times the transpose of right."""
    return [[sum(map(mul, x, y)) for y in right] for x in left]


def add(matrices):
    return [[sum(col) for col in zip(*rows)] for rows in zip(*matrices)]


def apply(operators, states):
    ks = [embed(op) for op in operators]
    n = len(states[0])
    result = []
    for rho in states:
        cols = list(zip(*embed(rho)))
        blocks = [dot_rows(dot_rows(k[:n], cols), k) for k in ks]
        result.append(recover(add(blocks)))
    return result


def partial_transpose(rho, b):
    # Transpose each b by b block by exchanging the row and column remainders.
    n = len(rho)
    return [[rho[i - i % b + j % b][j - j % b + i % b]
             for j in range(n)] for i in range(n)]


def trace(rho):
    return tuple(map(sum, zip(*(row[i] for i, row in enumerate(rho)))))


def mixer(n, rng):
    """Four unitary layers, each with denominator two."""
    value = [[int(i == j) for j in range(2 * n)] for i in range(2 * n)]
    for _ in range(4):
        perm = list(range(n))
        rng.shuffle(perm)
        m = [[(0, 0)] * n for _ in range(n)]
        for i in range(0, n - 1, 2):
            r, s = perm[i:i + 2]
            m[r][i], m[r][i + 1] = (1, 1), (1, -1)
            m[s][i], m[s][i + 1] = (1, 1), (-1, 1)
        if n % 2:
            m[perm[-1]][-1] = (0, 2)
        value = dot_rows(embed(m), list(zip(*value)))
    return value


def channel(n, rng):
    # Sandwich even and odd coordinate projections between two mixers.
    u, v = mixer(n, rng), mixer(n, rng)
    # Add a relative phase so even qubit outputs probe complex transpose.
    if n > 1:
        u[1], u[n + 1] = [-x for x in u[n + 1]], u[1]
    operators = []
    for parity in (0, 1):
        pv = [row if i % n % 2 == parity else [0] * (2 * n)
              for i, row in enumerate(v)]
        operators.append(recover(dot_rows(u[:n], list(zip(*pv)))))
    adjoints = [list(zip(*embed(op))) for op in operators]
    gram = add([dot_rows(k, k) for k in adjoints])
    check(gram, [[K_SCALE**2 * (i == j) for j in range(2 * n)]
                 for i in range(2 * n)], "Kraus completeness")
    return operators


def density(n, rng):
    # A Gram matrix plus a positive diagonal correction. Trace is exactly 2^12.
    x = [[(rng.randint(-8, 8), rng.randint(-8, 8)) for _ in range(3)]
         for _ in range(n)]
    rows = embed(x)
    rho = recover(dot_rows(rows[:n], rows))
    i = rng.randrange(n)
    gap = RHO_SCALE - trace(rho)[0]
    if gap < 0:
        raise ValueError("negative diagonal correction")
    rho[i][i] = (rho[i][i][0] + gap, 0)
    return rho


def pack(matrices, typ):
    """Encode [row][column][component][sample]."""
    values = [x for rows in zip(*matrices) for cells in zip(*rows)
              for plane in zip(*cells) for x in plane]
    return (typ * len(values))(*values)


def guarded(size):
    storage = (I64 * (size + 32))()
    ct.memset(storage, 0xA5, ct.sizeof(storage))
    return storage, (I64 * size).from_buffer(storage, 16 * ct.sizeof(I64))


def compare(storage, actual, wanted, label):
    sentinel = int.from_bytes(b"\xa5" * 8, "little", signed=True)
    check(storage[:16] + storage[-16:], [sentinel] * 32, label + " guard")
    if bytes(actual) != bytes(wanted):
        for i, (x, y) in enumerate(zip(actual, wanted)):
            check(x, y, f"{label} component {i}")
        raise ValueError(f"{label} length mismatch")


def elapsed(call):
    """Median CPU nanoseconds per batch, targeting 30 ms per timed sample."""
    start = process_time_ns()
    call()
    loops = max(1, 30_000_000 // max(1, process_time_ns() - start) + 1)
    samples = []
    for _ in range(7):
        start = process_time_ns()
        for _ in range(loops):
            call()
        samples.append((process_time_ns() - start) / loops)
    return median(samples)


def exercise(lib, paths, a, b, ops, states, *, tp=True, bench=False):
    n, nk, count = a * b, len(ops), len(states)
    flat = [x for op in ops for row in op for cell in row for x in cell]
    ks = (I32 * len(flat))(*flat)
    rho = pack(states, I32)
    saved_inputs = bytes(ks), bytes(rho)

    def reference():
        out = apply(ops, states)
        return out, [partial_transpose(m, b) for m in out], all(
            trace(m) == (EXPECTED, 0) for m in out)

    result, pt, ok = reference()
    check(ok, tp, "expected trace verdict")
    if tp:
        if b > 1 and count > 1 and result == pt:
            raise ValueError("test batch is invariant under partial transpose")
        for src, dst in zip(states, result):
            check(trace(src), (RHO_SCALE, 0), "input trace")
            check(Fraction(trace(dst)[0], EXPECTED), 1, "normalized trace")
    wanted, transposed = pack(result, I64), pack(pt, I64)
    timing = {"Python": elapsed(reference)} if bench else {}
    for isa in paths:
        label = f"{PATHS[isa]} {a}x{b} batch={count} nk={nk}"
        out_buf, out = guarded(len(rho))
        pt_buf, tmp = guarded(len(rho))

        def pipeline():
            return (lib.qc_apply(isa, n, nk, count, ks, rho, out),
                    lib.qc_pt(isa, a, b, count, out, tmp),
                    lib.qc_trace(isa, n, count, out, EXPECTED))

        check(pipeline(), (0, 0, 0 if tp else -4), label)
        if bench:
            timing[PATHS[isa]] = elapsed(pipeline)
        check((bytes(ks), bytes(rho)) == saved_inputs, True, label + " input integrity")
        compare(out_buf, out, wanted, label + " channel")
        compare(pt_buf, tmp, transposed, label + " partial transpose")
        check(lib.qc_pt(isa, a, b, count, tmp, out), 0, label + " involution")
        compare(out_buf, out, wanted, label + " involution")
    return timing


def validation(lib, isa):
    """Exercise preconditions, the two arithmetic bounds and trace failures."""
    small, big = (I32 * 64)(), (I64 * 64)()
    overlap = ct.cast(small, ct.POINTER(I64))
    offset = ct.cast(ct.byref(big, 8), ct.POINTER(I64))
    kmax, limit = (1 << 30) - 1, (1 << 63) - 1
    cases = [
        (lib.qc_apply, (0, 1, 1, small, small, big), -1),
        (lib.qc_apply, (10, 1, 1, small, small, big), -1),
        (lib.qc_apply, (1, 0, 1, small, small, big), -1),
        (lib.qc_apply, (1, 65, 1, small, small, big), -1),
        (lib.qc_apply, (1, 1, 0, small, small, big), -1),
        (lib.qc_apply, (1, 1, 1, None, small, big), -1),
        (lib.qc_apply, (1, 1, 1, small, None, big), -1),
        (lib.qc_apply, (1, 1, 1, small, small, None), -1),
        (lib.qc_apply, (1, 1, 1, small, small, overlap), -1),
        (lib.qc_apply, (1, 1, 1, (I32 * 2)(kmax + 1), (I32 * 2)(1), big), -3),
        (lib.qc_apply, (1, 3, 1, (I32 * 6)(kmax), (I32 * 2)(1), big), -3),
        (lib.qc_pt, (1, 1, 1, big, big), -1),
        (lib.qc_pt, (1, 1, 1, big, offset), -1),
        (lib.qc_pt, (1, 0, 1, big, offset), -1),
        (lib.qc_pt, (1, 1, 1, None, big), -1),
        (lib.qc_trace, (1, 1, None, 0), -1),
        (lib.qc_trace, (1, (1 << 20) + 1, big, 0), -1),
        (lib.qc_trace, (2, 1, (I64 * 8)(limit), 0), -3),
        (lib.qc_trace, (2, 1, (I64 * 8)(0, -limit - 1), 0), -3),
        (lib.qc_trace, (1, 1, (I64 * 2)(-41), -41), 0),
    ]
    # Real tail and imaginary vector lane, with all low bits zero.
    for index in (16, 31):
        fault = (I64 * 34)()
        fault[index] = 1 << 45
        cases.append((lib.qc_trace, (1, 17, fault, 0), -4))
    for i, (function, args, expected) in enumerate(cases):
        check(function(isa, *args), expected, f"{PATHS[isa]} {function.__name__} case {i}")
    return len(cases)


def batches():
    rng = Random(372187)
    for a, b in SIZES + ((4, 2),):
        n = a * b
        for count in (1, 3, 4, 7, 8, 15, 16, 17, 33):
            yield a, b, channel(n, rng), [density(n, rng) for _ in range(count)], True
    # Signed, non-Hermitian inputs exercise the full bilinear map.
    for n, nk in ((3, 5), (5, 7), (6, 3), (7, 1), (9, 64)):
        def dense():
            return [[(rng.randint(-4096, 4096), rng.randint(-4096, 4096))
                     for _ in range(n)] for _ in range(n)]
        yield 1, n, [dense() for _ in range(nk)], [dense() for _ in range(19)], False
    k = (1 << 30) - 1
    yield 1, 1, [[[(k, -k)]]] * 2, [[[(1, -1)]]] * 17, False
    extreme, zero = [[(-1 << 31, 0)]], [[(0, 0)]]
    yield 1, 1, [extreme], [zero] * 17, False
    yield 1, 1, [zero], [extreme] * 17, False


def verify(lib, paths):
    count = states = normalized = 0
    for a, b, ops, batch, tp in batches():
        exercise(lib, paths, a, b, ops, batch, tp=tp)
        count += 1
        states += len(batch)
        normalized += len(batch) if tp else 0
    cases = sum(validation(lib, isa) for isa in paths)
    for isa in (-1, 3, *set(range(3)).difference(paths)):
        check(lib.qc_supported(isa), 0, "unsupported ISA")
        check(lib.qc_apply(isa, 1, 1, 1, None, None, None), -2, "unsupported apply")
        check(lib.qc_pt(isa, 1, 1, 1, None, None), -2, "unsupported transpose")
        check(lib.qc_trace(isa, 1, 1, None, 0), -2, "unsupported trace")
        cases += 4
    print(f"native: paths={','.join(PATHS[i] for i in paths)} "
          f"batches={count} matrices={states} densities={normalized} "
          f"comparisons={count * len(paths)} validation={cases} mismatched_bits=0")


def peak_mib():
    # A Linux exec may inherit an earlier program's ru_maxrss.
    if sys.platform.startswith("linux"):
        try:
            for line in Path("/proc/self/status").read_text().splitlines():
                if line.startswith("VmHWM:"):
                    return int(line.split()[1]) / 1024
        except OSError:
            pass
    rss = getrusage(RUSAGE_SELF).ru_maxrss
    return rss / (2**20 if sys.platform == "darwin" else 1024)


def benchmark(lib, paths):
    print("apply + partial transpose + trace, median CPU time of 7 samples, 259 matrices")
    print("n path       ms/batch    vs_Python   vs_scalar")
    rng = Random(469480)
    for a, b in SIZES:
        n = a * b
        times = exercise(lib, paths, a, b, channel(n, rng),
                         [density(n, rng) for _ in range(259)], bench=True)
        for name, ns in times.items():
            print(f"{n} {name:9} {ns / 1e6:9.4f} {times['Python'] / ns:12.2f} "
                  f"{times['scalar'] / ns:11.4f}")
    print(f"peak RSS: {peak_mib():.2f} MiB")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bench", action="store_true", help="time checked batches")
    args = parser.parse_args()
    library = bind()
    available = [isa for isa in range(len(PATHS)) if library.qc_supported(isa)]
    check(library.qc_supported(0), 1, "scalar support")
    (benchmark if args.bench else verify)(library, available)
