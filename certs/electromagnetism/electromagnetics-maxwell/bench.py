"""Single-threaded periodic TMz benchmark, including a final bitwise comparison."""

import resource
import sys
from pathlib import Path
from statistics import median
from time import perf_counter_ns

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
from maxwell import tmz
from maxwell.native import ISA, Kernel, buffers, prepare

NX, NY, STEPS = 257, 256, 8


def benchmark():
    prepare()
    kernel = Kernel()
    start = tmz.seed(NX, NY, STEPS)
    result = None
    times = []
    for _ in range(4):
        state = start
        then = perf_counter_ns()
        for _ in range(STEPS):
            state = tmz.step(NX, NY, state)
        times.append(perf_counter_ns() - then)
        if result is not None and result != state:
            raise ArithmeticError("inconsistent oracle")
        result = state
    timings = {"python": median(times[1:])}
    for isa in kernel.paths:
        times = []
        for _ in range(12):
            working = buffers(start)
            then = perf_counter_ns()
            kernel.run(isa, NX, NY, STEPS, working)
            times.append(perf_counter_ns() - then)
            if tuple(map(list, working)) != result:
                raise ArithmeticError(f"{ISA[isa]} field mismatch")
        timings[ISA[isa]] = median(times[1:])
    print(f"{NX} x {NY} x {STEPS} steps, {NX * NY * STEPS} cell updates per run")
    print(f"{'path':<12}{'ms':>11}{'ns/cell':>11}{'vs Python':>12}{'vs scalar':>12}")
    for path, elapsed in timings.items():
        relative = f"{timings['scalar']/elapsed:.2f}x" if path != "python" else "-"
        print(f"{path:<12}{elapsed/1e6:11.4f}{elapsed/(NX*NY*STEPS):11.3f}"
              f"{timings['python']/elapsed:11.2f}x{relative:>12}")
    print(f"peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss} KiB (Linux)")
    print("0 differing bits")


if __name__ == "__main__":
    benchmark()
