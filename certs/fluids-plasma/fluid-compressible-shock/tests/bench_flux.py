"""Measure median process CPU time over repeated runs on identical data."""

from hashlib import sha256
from pathlib import Path
from statistics import median
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_flux import execute, initial, kernels


def main():
    n, steps, repeats = 4096, 2048, 7
    print(f"periodic, {n} cells x {steps} steps, median of {repeats} CPU times")
    for model in ("burgers", "euler"):
        state = initial(model, n)
        reference = None
        for isa in kernels():
            proc = execute(isa, state, steps, repeats=repeats)
            times = [float(x) for x in proc.stderr.splitlines()]
            if len(times) != repeats or min(times) <= 0:
                raise RuntimeError("invalid timing record")
            elapsed = median(times)
            if isa == "scalar":
                reference = proc.stdout
                baseline = elapsed
            if reference != proc.stdout:
                raise ArithmeticError(f"benchmark mismatch for {isa}")
            rate = n * steps / elapsed / 1e6
            print(f"{model:8s} {isa:8s} {rate:8.2f} Mcell/s  {baseline / elapsed:.2f}x",
                  file=sys.stderr)
        print(f"{model} final state sha256 {sha256(reference).hexdigest()}")


if __name__ == "__main__":
    main()
