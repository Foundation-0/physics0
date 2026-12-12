"""Single-process warm-buffer timings. Every timed path first passes exact replay."""

import argparse
import os
from pathlib import Path
from random import Random
import resource
from statistics import median
import subprocess
import sys
from time import perf_counter_ns

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

import native
import oracle

SAMPLES = 9


def measure(function, args, repetitions):
    """Median nanoseconds per call across equal-length batches."""
    times = []
    for _ in range(SAMPLES):
        start = perf_counter_ns()
        for _ in range(repetitions):
            function(*args)
        times.append((perf_counter_ns() - start) / repetitions)
    return median(times)


def benchmark(lib, name, prefix, columns, n_outputs, timed):
    n = len(columns[0])
    python = getattr(oracle, name)
    kernel = getattr(lib, "fv_" + name)
    verify = getattr(lib, "fv_verify_" + name)
    reference = python(*prefix, *columns)
    sizes = [n] if name == "pairs" else []
    src = native.inputs(*columns)
    times = {"Python": measure(python, (*prefix, *columns), 1)} if timed else {}
    checked = []
    for isa, label in native.ISAS.items():
        if not lib.fv_supported(isa):
            continue
        dest = native.outputs(n, n_outputs)
        args = [*sizes, *prefix, *src, *dest]
        if kernel(isa, *args) or verify(*args) or tuple(map(list, dest)) != reference:
            raise ArithmeticError(f"{label} {name} failed validation")
        checked.append(label)
        if timed:
            times[label] = measure(kernel, (isa, *args), 300)
        if verify(*args):
            raise ArithmeticError(f"{label} {name} failed final validation")
    print(f"verified {n} {name} items on {', '.join(checked)}")
    for label, elapsed in times.items():
        print(f"{name:6s} {label:9s} {n:6d} {elapsed / n:10.3f} "
              f"{times['Python'] / elapsed:10.2f} {times['scalar'] / elapsed:10.2f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--time", action="store_true", help="include variable timings and peak RSS")
    timed = parser.parse_args().time
    os.environ["OMP_NUM_THREADS"] = "1"
    if not (ROOT / "build" / "libfluid.so").exists():
        subprocess.run(["make", "native"], cwd=ROOT, check=True, stdout=sys.stderr)
    lib = native.load()
    rng = Random(4729)
    if timed:
        print("kernel path       count    ns/item  vs Python  vs scalar")
    w, h = 257, 127
    faces = [[rng.randint(-2**31, 2**31 - 1) for _ in range(w*h)] for _ in range(2)]
    benchmark(lib, "grid", (w, h), faces, 2, timed)
    n = 32771
    coords = [[rng.randrange(-2**27, 2**27) for _ in range(n)] for _ in range(2)]
    gamma = [rng.randint(-2**31, 2**31 - 1) for _ in range(n)]
    benchmark(lib, "pairs", (2**27, 1), [*coords, gamma], 3, timed)
    if not timed:
        return
    scale = 2**20 if sys.platform == "darwin" else 1024
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / scale
    print(f"peak RSS {peak:.2f} MiB")


if __name__ == "__main__":
    main()
