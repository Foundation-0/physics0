"""Reconstruct each canonical record and hash only matched bytes."""
import hashlib
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

import drive
import duality
import ising
import lee
from exact import require


def lines():
    for suite in (ising, duality, lee, drive):
        for record in suite.records():
            require(record and all(32 <= ord(c) < 127 for c in record), "invalid ASCII")
            yield record.encode("ascii") + b"\n"


def verify(stream):
    digest = hashlib.sha256()
    for index, expected in enumerate(lines(), 1):
        data = stream.read(len(expected))
        require(data == expected, f"record {index} differs")
        digest.update(data)
    require(stream.read(1) == b"", "trailing data")
    return digest.hexdigest()


def main():
    require(len(sys.argv) == 2, "usage: verify.py CORPUS | --emit")
    if sys.argv[1] == "--emit":
        sys.stdout.buffer.writelines(lines())
    else:
        with open(sys.argv[1], "rb") as stream:
            print(verify(stream))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as exc:
        sys.exit(f"verification failed: {exc}")
