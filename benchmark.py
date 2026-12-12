"""Single-threaded median wall time for the same periodic rollout on every path."""

import argparse
from pathlib import Path
from resource import RUSAGE_SELF, getrusage
from statistics import median
import sys
from time import perf_counter_ns

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
from thermocert import native, oracle

W, H, STEPS, SAMPLES = 512, 256, 6, 5


def run_python(start):
    current = start
    begin = perf_counter_ns()
    for _ in range(STEPS):
        current = oracle.step(W, H, *current)
    return perf_counter_ns() - begin, current


def run_c(kernel, isa, start):
    current, other = native.buffers(W * H, start), native.buffers(W * H)
    begin = perf_counter_ns()
    for _ in range(STEPS):
        kernel.step(isa, W, H, current, other)
        current, other = other, current
    elapsed = perf_counter_ns() - begin
    kernel.verify(W, H, other, current)
    return elapsed, tuple(map(list, current))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--time", action="store_true",
                        help="also measure wall time, relative speed and peak RSS")
    args = parser.parse_args()
    kernel = native.Kernel()
    start = oracle.initial(W, H)
    times = {"python": []}
    times.update({native.NAMES[i]: [] for i in kernel.supported})
    _, reference = run_python(start)
    initial, final = oracle.totals(*start), oracle.totals(*reference)
    if initial[:2] != final[:2] or final[2] < initial[2]:
        raise ArithmeticError("reference balance failed")
    for isa in kernel.supported:
        if run_c(kernel, isa, start)[1] != reference:
            raise ArithmeticError("warmup disagrees with reference")
    print(f"{W} x {H}, {STEPS} steps, exact agreement on {', '.join(times)}")
    print(f"drift {final[0]-initial[0]}, {final[1]-initial[1]}   entropy gain {final[2]-initial[2]}")
    if not args.time:
        return
    for _ in range(SAMPLES):
        timing, state = run_python(start)
        if state != reference:
            raise ArithmeticError("inconsistent oracle")
        times["python"].append(timing)
        for isa in kernel.supported:
            timing, state = run_c(kernel, isa, start)
            if state != reference:
                raise ArithmeticError(f"incorrect final grid on {native.NAMES[isa]}")
            times[native.NAMES[isa]].append(timing)

    print(f"median of {SAMPLES} after one warmup")
    print("path          ms     ns/cell-step    vs Python    vs scalar")
    elapsed = {k: median(v) for k, v in times.items()}
    for name, ns in elapsed.items():
        print(f"{name:8} {ns/1e6:8.3f} {ns/(W*H*STEPS):16.3f}"
              f" {elapsed['python']/ns:12.2f} {elapsed['scalar']/ns:12.4f}")
    rss = getrusage(RUSAGE_SELF).ru_maxrss
    print(f"peak RSS {rss / (2**20 if sys.platform == 'darwin' else 1024):.2f} MiB")


if __name__ == "__main__":
    main()
