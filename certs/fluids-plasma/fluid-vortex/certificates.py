"""Generate or replay the ordered corpus of compact, exact JSON Lines."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

import flows
import mac
import vortices

MODULES = {"vortex": vortices, "mac": mac, "flow": flows}
DATA = ROOT / "data" / "certificates.jsonl"
MAX_LINE = 65536


class Rejected(ValueError):
    """A line or a corpus fails structural or mathematical verification."""


def records():
    for module in MODULES.values():
        yield from module.records()


def _rational(value):
    if type(value) is Fraction:
        return value.numerator if value.denominator == 1 else str(value)
    raise TypeError("unsupported certificate value")


def encode(record):
    return (json.dumps(record, sort_keys=True, ensure_ascii=True, allow_nan=False,
                       separators=(",", ":"), default=_rational) + "\n").encode("ascii")


def _restore(value):
    if type(value) is dict:
        return {k: _restore(v) for k, v in value.items()}
    if type(value) is list:
        return [_restore(v) for v in value]
    if type(value) is str and re.fullmatch(r"-?[0-9]{1,80}/[0-9]{1,80}", value):
        return Fraction(value)
    return value


def _integer(text):
    if len(text) > 256:
        raise Rejected("oversized integer")
    return int(text)


def _no_float(text):
    raise Rejected("unexpected floating-point literal")


def _limits(kind, payload):
    """Bound work before the dense solve, pair expansion or polynomial division."""
    if not isinstance(payload, dict):
        raise Rejected("invalid input object")
    if kind == "mac":
        nx, ny = payload["nx"], payload["ny"]
        if type(nx) is not int or type(ny) is not int or not (2 <= nx <= 8 and 2 <= ny <= 8):
            raise Rejected("grid outside replay limits")
    if kind == "vortex":
        n = payload.get("n", 2)
        if type(n) is not int or n > 1024 or len(payload.get("vortices", [])) > 32:
            raise Rejected("vortex count outside replay limits")
    if kind == "flow" and len(payload.get("coefficients", [])) > 16:
        raise Rejected("polynomial outside replay limits")


def verify_line(raw, fixture=None):
    """Return the verified record. Require the unique byte encoding of the result."""
    if not isinstance(raw, bytes) or len(raw) > MAX_LINE:
        raise Rejected("invalid line size or type")
    try:
        decoded = json.loads(raw.decode("ascii"), parse_float=_no_float,
                             parse_int=_integer, parse_constant=_no_float)
        if type(decoded) is not dict or set(decoded) != {"kind", "input", "result"}:
            raise Rejected("invalid envelope")
        kind = decoded["kind"]
        payload = _restore(decoded["input"])
        if fixture is not None and (kind != fixture["kind"] or
                                    encode(payload) != encode(fixture["input"])):
            raise Rejected("unexpected fixture")
        _limits(kind, payload)
        result = MODULES[kind].certify(payload)
        expected = dict(kind=kind, input=payload, result=result)
        # Also rejects duplicate keys, nonreduced fractions, bool/int swaps in
        # results and any ignored suffix. Never rely on loose JSON equality.
        if encode(expected) != raw:
            raise Rejected("certificate differs from canonical replay")
        return expected
    except Rejected:
        raise
    except (ArithmeticError, ValueError, TypeError, LookupError, RecursionError) as exc:
        raise Rejected("invalid certificate input") from exc


def verify_stream(stream):
    """Enforce completeness, order and fixture identity in addition to replay."""
    counts = Counter()
    for number, fixture in enumerate(records(), start=1):
        try:
            record = verify_line(stream.readline(MAX_LINE + 1), fixture)
        except Rejected as exc:
            raise Rejected(f"line {number} failed, {exc}") from exc
        counts[record["kind"]] += 1
    if stream.read(1):
        raise Rejected("trailing data")
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--write", action="store_true", help="rebuild the bundled corpus")
    options.add_argument("--file", type=Path, default=DATA, help="replay a copy of the corpus")
    args = parser.parse_args()
    if args.write:
        content = b"".join(map(encode, records()))
        DATA.write_bytes(content)
    try:
        with args.file.open("rb") as stream:
            counts = verify_stream(stream)
    except (Rejected, OSError) as exc:
        parser.exit(1, f"verification failed, {exc}\n")
    print(f"verified {sum(counts.values())} records", dict(counts))


if __name__ == "__main__":
    main()
