"""Reject valid-looking false claims and noncanonical certificate streams."""

from fractions import Fraction
from io import BytesIO
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from qcert.records import MAX_LINE, canonical, evidence, verify


def changes(container):
    """Change one leaf at a time. Keep rationals reduced and types intact."""
    indices = container.keys() if isinstance(container, dict) else range(len(container))
    for key in indices:
        item = container[key]
        if isinstance(item, (list, dict)):
            yield from changes(item)
            continue
        if type(item) is bool:
            container[key] = not item
        elif type(item) is int:
            container[key] = item + 1
        else:
            try:
                container[key] = str(Fraction(item) + 1)
            except ValueError:
                container[key] = item + "!"
        yield
        container[key] = item


def framing(line):
    yield line[:-1]
    yield line[:-1] + b"\r\n"
    yield line.replace(b'"proof":', b'"extra":0,"proof":', 1)
    yield line.replace(b'"id":', b'"id":null,"id":', 1)
    yield line.replace(b'"id":', b'"id":NaN,"id":', 1)
    yield line + b"\x00"
    yield line + line
    yield line[:len(line)//2] + b"\n"
    yield b"\xff" + line


def reject(data, records):
    try:
        verify(BytesIO(data), records)
    except ValueError:
        return
    raise RuntimeError("corrupt stream accepted")


def main():
    records = list(evidence())
    original = (ROOT / "data" / "certificates.jsonl").read_bytes()
    verify(BytesIO(original), records)
    leaves = malformed = 0
    for name, payload in records:
        line = canonical(name, payload)
        proof = json.loads(line)["proof"]
        for _ in changes(proof):
            changed = canonical(name, proof)
            if changed == line:
                raise RuntimeError("empty corruption")
            reject(changed, [(name, payload)])
            leaves += 1
        for data in framing(line):
            reject(data, [(name, payload)])
            malformed += 1
    lines = original.splitlines(keepends=True)
    for data in (b"", b"[" * (MAX_LINE + 1), b"".join(lines[1:]),
                 b"".join(reversed(lines)), original + b"\n",
                 original + lines[0], b"".join(lines[:-1])):
        reject(data, records)
        malformed += 1
    total = leaves + malformed
    if leaves < 500:
        raise RuntimeError("too few corruptions")
    print(f"JSONL rejected {total}/{total} corruptions ({leaves} values, "
          f"{malformed} framing and schema)")


if __name__ == "__main__":
    main()
