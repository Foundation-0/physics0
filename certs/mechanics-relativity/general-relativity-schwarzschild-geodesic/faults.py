"""Exercise the native executable as a separate process, including its parser."""

import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

ISCO = [2, 12, 1, 48, 1, 8, 9, 108, 1, 8, 12, 4, 3, 0, 1,
        0, 0, 1, 1, 0, -1, 1, 1]


def encode(values):
    return (" ".join(map(str, values))+"\n").encode("ascii")


def damaged_rows():
    line = encode(ISCO)
    yield b""
    yield line[:-1] + b" 0\n"
    yield line[:-1] + b"\0\n"
    yield line + b"\n"
    yield encode(ISCO[:-1])
    yield b" " * 512 + line
    yield b"9999999999999999999999 " + line[2:]
    yield b"2.5 " + line[2:]
    yield b"2x " + line[2:]
    yield line * 65537
    sign = (-1, 1)
    flag = (0, 1)
    ratio = [(0, 3000000), (1, 100000)]
    limits = ([(1, 32), (1, 256), flag] + ratio*3 + [(5, 256)]*2 + ratio
              + [(-8, 8)]*2 + [sign, sign, flag, flag, sign, sign, flag, flag])
    for i, (low, high) in enumerate(limits):
        for bad in (low-1, high+1):
            yield encode(ISCO[:i] + [bad] + ISCO[i+1:])


def main(executable):
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "input"

        def probe(payload, status, expected):
            path.write_bytes(payload)
            result = subprocess.run([executable, path], check=False, capture_output=True)
            if result.returncode != status or not result.stderr.startswith(expected):
                raise RuntimeError(f"incorrect status or diagnostic: {result!r}")
            if status == 0 and (result.stderr or b"differing_bits=0" not in result.stdout):
                raise RuntimeError("valid control failed")
            return result.stderr

        probe(encode(ISCO)*9, 0, b"")
        rejected = 0
        for malformed in damaged_rows():
            probe(malformed, 1, b"invalid batch")
            rejected += 1
        # Flip one answer at a time, within the accepted encoding. Eight
        # simultaneous rows exercise a full vector on the selected backend.
        for i in range(15, 23):
            wrong = ISCO.copy()
            wrong[i] = int(ISCO[i] == 0)
            if b" xor " not in probe(encode(wrong)*8, 1, b""):
                raise RuntimeError("expected an arithmetic mismatch")
            rejected += 1
    print(f"native interface PASS corruptions_rejected={rejected}")


if __name__ == "__main__":
    main(sys.argv[1])
