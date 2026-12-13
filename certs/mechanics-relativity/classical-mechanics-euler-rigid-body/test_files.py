"""Send damaged files through the command-line readers in a temporary directory."""

import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent


def reject(command, reason):
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    if (result.returncode != 1 or reason not in result.stderr
            or "Sanitizer" in result.stderr or "runtime error:" in result.stderr):
        raise RuntimeError(f"expected rejection for {reason!r}, got {result}")


def python_files(folder):
    python = [sys.executable, "-I", "-B"]
    if sys.flags.optimize:
        python.append("-O")
    if "error" in sys.warnoptions:
        python.extend(["-W", "error"])
    tests = 0
    for name, key in (("inertia", "quadratic"), ("euler", "casimir"), ("rotations", "h")):
        script = "verify_" + name + ".py"
        shutil.copyfile(ROOT / script, folder / script)
        command = [*python, folder / script]
        filename = name + ".jsonl"
        fixture = folder / "data" / filename
        raw = (ROOT / "data" / filename).read_text(encoding="ascii")
        first, remaining = raw.split("\n", 1)
        record = json.loads(first)
        record[key] = "9999"
        for line in (json.dumps(record), '{"' + key + '":"0",' + first[1:]):
            fixture.write_text(line + "\n" + remaining, encoding="ascii")
            reject(command, "Invalid:")
            tests += 1
    return tests


def native_files(folder, binary):
    raw = (ROOT / "data" / "native.jsonl").read_bytes()
    prefix, last, _ = raw.rsplit(b"\n", 2)
    path = folder / "damaged.jsonl"
    count = 0
    # Preserve the shape, grammar and input ranges. Each change must reach
    # the scalar comparison in the masked tail, including both zero fields.
    for index in range(18):
        row = json.loads(last)
        row[index] += 1
        encoded = json.dumps(row, separators=(",", ":")).encode("ascii")
        path.write_bytes(prefix + b"\n" + encoded + b"\n")
        reject([binary, path], "scalar line 8195 output")
        count += 1
    for payload in (raw[:-1], prefix + b"\n", raw + last + b"\n", b"\0" + raw,
                    b"[" * 512 + raw, raw.replace(b"[1,", b"[9223372036854775808,", 1)):
        path.write_bytes(payload)
        reject([binary, path], "Expected 8195 newline-terminated arrays")
        count += 1
    return count


def main():
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        (folder / "data").mkdir()
        py = python_files(folder)
        native = sum(native_files(folder, Path(arg).resolve()) for arg in sys.argv[1:])
    print(f"file corruption PASS Python={py} native={native}")


if __name__ == "__main__":
    main()
