"""Create or verify canonical, exact thermodynamic certificate records."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
from thermocert import cycles, stability, transport

CORPUS = ROOT / "data" / "certificates.jsonl"
MODULES = (cycles, stability, transport)
MODELS = {kind: module for module in MODULES for kind in module.KINDS}
MAX_LINE = 16384
NUMBER = re.compile(r"-?(?:0|[1-9][0-9]{0,127})(?:/[1-9][0-9]{0,127})?")


def rational(value):
    if type(value) is not str or not NUMBER.fullmatch(value):
        raise ValueError("expected a rational string with at most 128 digits per part")
    answer = Fraction(value)
    if str(answer) != value:
        raise ValueError("expected reduced rational in canonical form")
    return answer


def encode(obj):
    return (json.dumps(obj, sort_keys=True, separators=(",", ":"),
                       allow_nan=False) + "\n").encode("ascii")


def record(kind, inputs):
    """Calculate a certificate, including evidence for any obstruction."""
    if type(kind) is not str or kind not in MODELS:
        raise ValueError("unknown kind")
    outputs = MODELS[kind].evaluate(kind, inputs)
    return {
        "kind": kind,
        "inputs": {k: str(v) for k, v in inputs.items()},
        "certificate": {k: str(v) for k, v in outputs.items()},
    }


def corpus():
    for module in MODULES:
        for kind, inputs in module.cases():
            yield encode(record(kind, inputs))


def verify_line(raw, relations=None):
    """Replay a record without trusting any submitted derived quantity."""
    if type(raw) is not bytes or not 1 <= len(raw) <= MAX_LINE:
        raise ValueError("invalid record length or type")
    try:
        obj = json.loads(raw.decode("ascii"))
    except (UnicodeError, RecursionError, json.JSONDecodeError) as exc:
        raise ValueError("invalid JSON record") from exc
    if (type(obj) is not dict or obj.keys() != {"kind", "inputs", "certificate"}
            or type(obj["inputs"]) is not dict or type(obj["certificate"]) is not dict):
        raise ValueError("invalid record schema")
    inputs = {k: rational(v) for k, v in obj["inputs"].items()}
    expected = record(obj["kind"], inputs)
    # Comparing exact serialized bytes also catches duplicate keys, alternate
    # encodings, missing newlines, spurious fields and JSON type confusion.
    if raw != encode(expected):
        raise ValueError("certificate mismatch or noncanonical encoding")
    if relations is not None and not relations.accepts(obj):
        raise ValueError("native balance mismatch or arithmetic capacity exceeded")
    return expected["certificate"]["status"]


def verify(stream, *, pinned=False, relations=None):
    """Check a stream. In pinned mode also require the full ordered fixture set."""
    counts = Counter()
    generated = corpus() if pinned else None
    number = 0
    while raw := stream.readline(MAX_LINE + 1):
        number += 1
        try:
            counts[verify_line(raw, relations)] += 1
            if pinned and raw != next(generated, None):
                raise ValueError("unexpected record in reference corpus")
        except ValueError as exc:
            raise ValueError(f"record {number}: {exc}") from exc
    if not number or (pinned and next(generated, None) is not None):
        raise ValueError("empty or incomplete corpus")
    return counts


def contrasts():
    x = stability.near_spinodal()
    exact = stability.evaluate("van_der_waals", x)["dp_dv"]
    rounded = stability.binary64_slope(x["t"], x["v"])
    print(f"vdW dp/dv  exact {exact}  binary64 {rounded:.17g}")
    for x in transport.near_singular():
        z = transport.evaluate("onsager", x)
        det, sigma = transport.binary64(x)
        print(f"det(L)     exact {z['symmetric_det']}  binary64 {det:.17g}")
        print(f"sigma      exact {z['sigma']}  binary64 {sigma:.17g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--emit", action="store_true", help="write reference JSON lines to stdout")
    group.add_argument("--check", type=Path, help="verify a user-supplied JSON lines file")
    group.add_argument("--contrast", action="store_true", help="show binary64 failures")
    parser.add_argument("--native", action="store_true", help="also check rational relations in C")
    args = parser.parse_args()
    if args.native and (args.emit or args.contrast):
        parser.error("--native requires a verification operation")
    if args.emit:
        sys.stdout.buffer.writelines(corpus())
    elif args.contrast:
        contrasts()
    else:
        try:
            relations = None
            if args.native:
                from thermocert.native import Relations
                relations = Relations()
            with (args.check or CORPUS).open("rb") as stream:
                counts = verify(stream, pinned=args.check is None, relations=relations)
        except (OSError, ValueError) as exc:
            parser.exit(1, f"rejected: {exc}\n")
        print(f"verified {sum(counts.values())} records")
        for status, count in sorted(counts.items()):
            print(f"{status:24} {count:3}")


if __name__ == "__main__":
    main()
