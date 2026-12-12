"""Inject algorithm errors into private copies of the generators.

A mutant must run successfully, write a valid new manifest, and fail independent
mathematical replay. A crash or a stale digest does not count as a detection.
"""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import verify


# Module, original operation, replacement, first failing table.
FAULTS = [
    ("graphs", "children > 1", "children > 0", "graphs"),
    ("graphs", "inverse[r] -= weight", "inverse[r] += weight", "graphs"),
    ("graphs", "values[mask] -=", "values[mask] +=", "graphs"),
    ("graphs", "sum(inverse.values())", "0", "graphs"),
    ("generate", "n + k - 2", "n + k - 1", "virial"),
    ("generate", "Q(2**(n - 1)", "Q(3**(n - 1)", "virial"),
    ("physics", "(-k)**(k - 1)", "k**(k - 1)", "binary32"),
    ("physics", "-1 - Q(1, n - 1)", "-1 + Q(1, n - 1)", "tonks"),
    ("physics", "[16, -12, 0, 1]", "[16, -12, 0, 2]", "sphere"),
    ("physics", "Q(22, 7)**2 / 18", "Q(22, 7)**2 / 16", "sphere"),
    ("physics", "[1, 2, 3], 2", "[1, 2, 3], 3", "eos"),
    ("physics", "[1, 1, 1, -1]", "[1, 1, 1, 1]", "eos"),
    ("physics", "e - 23", "e - 24", "binary32"),
]


def challenge(directory):
    reference = verify.reference()
    sources = {name: (ROOT / f"{name}.py").read_text(encoding="utf-8")
               for name in ("generate", "graphs", "physics")}
    for name, source in sources.items():
        (directory / f"{name}.py").write_text(source, encoding="utf-8")
    command = [sys.executable, "-I", "-B"]
    if sys.flags.optimize:
        command.append("-O")
    for option in sys.warnoptions:
        command.extend(["-W", option])
    command.extend(["generate.py", "--write"])

    def produce():
        subprocess.run(command, cwd=directory, stdout=subprocess.DEVNULL, check=True)

    produce()
    verify.read(directory, reference)
    manifest = directory / "SHA256SUMS"
    manifest.write_bytes(manifest.read_bytes()[1:])
    verify.rejected(verify.read, directory, reference)

    for module, old, new, table in FAULTS:
        source = sources[module]
        if source.count(old) != 1:
            raise ValueError(f"mutation target is ambiguous or missing: {old}")
        target = directory / f"{module}.py"
        target.write_text(source.replace(old, new), encoding="utf-8")
        produce()
        try:
            verify.read(directory, reference)
        except verify.Discrepancy as error:
            if not str(error).startswith(f"{table}.jsonl line "):
                raise
        else:
            raise RuntimeError(f"surviving mutation: {module} {old}")
        target.write_text(source, encoding="utf-8")
    print(f"Rejected {len(FAULTS)} faulty generators with fresh hashes and 1 damaged manifest")


if __name__ == "__main__":
    with TemporaryDirectory() as temp:
        challenge(Path(temp))
