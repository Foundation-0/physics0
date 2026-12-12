"""Canonical, bounded wire format for exact gas certificates."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import zip_longest
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import shock

CORPUS = ROOT / "data" / "jumps.txt"
ARITY = {"S": 13, "X": 13, "I": 4}
LIMIT = 2**63 - 1
MAX_LINE = 2 + 13 * 41  # tag, LF and 13 signed fractions with leading spaces
TOKEN = re.compile(rb"(0|-?[1-9][0-9]{0,18})/([1-9][0-9]{0,18})")


def encode(row):
    """Serialize field values without making any physical claim."""
    tag, *values = row
    if tag not in ARITY or len(values) != ARITY[tag]:
        raise ValueError("bad tag or field count")
    fields = [tag]
    for value in values:
        if type(value) not in (int, Fraction):
            raise ValueError("exact values required")
        n, d = value.numerator, value.denominator
        if max(abs(n), d) > LIMIT:
            raise ValueError("out of wire range")
        fields.append(f"{n}/{d}")
    return (" ".join(fields) + "\n").encode("ascii")


def decode(line):
    """Return a canonical row. Physical verification is a separate step."""
    if len(line) > MAX_LINE or not line.endswith(b"\n"):
        raise ValueError("oversize or unterminated line")
    code, *fields = line[:-1].split(b" ")
    tag = code.decode("ascii")
    if tag not in ARITY or len(fields) != ARITY[tag]:
        raise ValueError("bad tag or field count")
    values = []
    for field in fields:
        match = TOKEN.fullmatch(field)
        if not match:
            raise ValueError("noncanonical number")
        n, d = map(int, match.groups())
        value = Fraction(n, d)
        if max(abs(n), d) > LIMIT or value.denominator != d:
            raise ValueError("oversize or unreduced number")
        values.append(value)
    return (tag, *values)


def check(stream, *, corpus=False):
    """Verify local claims, and optionally the exact grid and its ordering."""
    counts = Counter()
    lines = iter(lambda: stream.readline(MAX_LINE + 1), b"")
    pairs = (zip_longest(lines, shock.rows()) if corpus
             else ((line, None) for line in lines))
    for index, (line, expected) in enumerate(pairs, start=1):
        try:
            if line is None:
                raise ValueError("incomplete corpus")
            row = decode(line)
            shock.verify(row)
            if corpus and row != expected:
                raise ValueError("unexpected row or order")
            counts[row[0]] += 1
        except ValueError as error:
            raise ValueError(f"line {index}: {error}") from error
    if not counts:
        raise ValueError("empty stream")
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--generate", action="store_true", help="write the checked grid to stdout")
    group.add_argument("--stdin", action="store_true", help="check individual claims from stdin")
    args = parser.parse_args()
    if args.generate:
        for row in shock.rows():
            shock.verify(row)
            sys.stdout.buffer.write(encode(row))
        return
    if args.stdin:
        counts = check(sys.stdin.buffer)
    else:
        with CORPUS.open("rb") as stream:
            counts = check(stream, corpus=True)
    print(f"Verified {sum(counts.values())} records "
          f"({counts['S']} compression, {counts['X']} expansion, {counts['I']} isentropic)")


if __name__ == "__main__":
    try:
        main()
    except ValueError as exc:
        sys.exit(str(exc))
