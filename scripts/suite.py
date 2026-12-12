"""Linux verifier parity and full-process benchmarks. Times are integer ns."""
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys

CORPUS = "corpus/certificates.txt"
FAST = [".build/verify", CORPUS]
SAFE = [".build/verify-san", CORPUS]
MODES = (("-B",), ("-O", "-B"), ("-B", "-W", "error"), ("-O", "-B", "-W", "error"))
LIMIT_KIB = 250 * 1024


def python_cmd(mode):
    return [sys.executable, "-I", *mode, "python/verify.py", CORPUS]


def run(command, expected):
    result = subprocess.run([".build/measure", *command], capture_output=True)
    metrics = re.fullmatch(rb"([0-9]+) ([0-9]+)\n", result.stderr)
    if result.returncode or result.stdout != expected or not metrics:
        raise ValueError(f"verification failed: {result}")
    elapsed, peak = map(int, metrics.groups())
    if not 0 < peak < LIMIT_KIB:
        raise ValueError(f"RSS outside budget: {peak} KiB")
    return elapsed, peak


def verify(expected):
    for command in [*(python_cmd(mode) for mode in MODES), FAST, SAFE]:
        _, peak = run(command, expected)
        name = " ".join([Path(command[0]).name, *command[1:-1]])
        print(f"{name} | {peak} KiB | {expected.decode().strip()}")


def benchmark(expected):
    commands = {"Python": python_cmd(MODES[0]), "C11": FAST}
    samples = {key: [] for key in commands}
    for command in commands.values():
        run(command, expected)
    for _ in range(3):
        for key, command in commands.items():
            samples[key].append(run(command, expected))
    medians = {}
    for key, data in samples.items():
        times = [ns for ns, _ in data]
        medians[key] = sorted(times)[1]
        peak = max(rss for _, rss in data)
        print(f"{key} | {times} ns | median {medians[key]} ns | peak {peak} KiB")
    a, b = medians.values()
    print(f"C11 speedup {a}/{b} | {a // b}x rounded down")


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in ("verify", "benchmark"):
        sys.exit("usage: suite.py verify | benchmark")
    os.chdir(Path(__file__).resolve().parents[1])
    os.environ.update(OMP_NUM_THREADS="1", CUDA_VISIBLE_DEVICES="")
    data = Path(CORPUS).read_bytes()
    expected = hashlib.sha256(data).hexdigest().encode() + b"\n"
    print(f"{len(data.splitlines())} records | {len(data)} bytes")
    (verify if sys.argv[1] == "verify" else benchmark)(expected)


if __name__ == "__main__":
    main()
