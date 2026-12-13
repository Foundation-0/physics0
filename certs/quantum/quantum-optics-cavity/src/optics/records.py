"""Parse a bounded canonical line and recompute every field independently."""

import re
from fractions import Fraction as Q
from itertools import chain, zip_longest

if __package__:
    from . import drift, physics
else:
    import sys
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from optics import drift, physics

SCHEMA = {**physics.SCHEMA, **drift.SCHEMA}
LIMIT = 1024
NUMBER = re.compile(r"(-?[1-9][0-9]{0,18}|0)(?:/([1-9][0-9]{0,18}))?", re.ASCII)


def rational(token):
    match = NUMBER.fullmatch(token)
    if not match:
        raise ValueError("invalid rational")
    value = Q(int(match[1]), int(match[2] or 1))
    if str(value) != token or max(abs(value.numerator), value.denominator) >= 2**63:
        raise ValueError("noncanonical or out-of-range rational")
    return value


def outputs(kind, inputs):
    model = drift if kind == "drift" else physics
    return model.compute(kind, *inputs)


def encode(kind, inputs, results):
    return (" ".join((kind, *map(str, inputs), *map(str, results))) + "\n").encode("ascii")


def verify(line):
    """Return (family, inputs, results) only after semantic verification."""
    if len(line) > LIMIT or not line.endswith(b"\n"):
        raise ValueError("overlong or unterminated record")
    kind, *tokens = line[:-1].decode("ascii").split(" ")
    if kind not in SCHEMA:
        raise ValueError("unknown family")
    args, fields = SCHEMA[kind]
    if len(tokens) != len(args) + len(fields):
        raise ValueError("incorrect field count")
    values = tuple(map(rational, tokens))
    inputs, results = values[:len(args)], values[len(args):]
    expected = outputs(kind, inputs)
    if expected != results:
        bad = [k for k, a, b in zip(fields, results, expected) if a != b]
        raise ValueError(f"{kind} mismatch in {', '.join(bad)}")
    return kind, inputs, results


def cases():
    return chain(physics.cases(), drift.cases())


def lines(stream):
    while line := stream.readline(LIMIT + 1):
        yield line


def check(stream, *, corpus=False):
    """Optionally require the complete ordered set of reference inputs."""
    count = 0
    rows = zip_longest(lines(stream), cases() if corpus else ())
    for count, (line, expected) in enumerate(rows, 1):
        try:
            if line is None:
                raise ValueError("missing record")
            kind, inputs, _ = verify(line)
            if corpus and expected != (kind, inputs):
                raise ValueError("unexpected input or order")
        except ValueError as exc:
            raise ValueError(f"line {count}: {exc}") from exc
    if not count:
        raise ValueError("empty input")
    return count
