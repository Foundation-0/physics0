"""Deterministic, bounded replay of a fixed corpus of exact claims."""

from fractions import Fraction as F
import json
from math import lcm

if __name__ == "__main__":
    from pathlib import Path
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from qcert.channels import certify, examples, non_tp, transpose_obstruction
from qcert.drift import NEAR, drift
from qcert.exact import I, Q, require
from qcert.processing import processing
from qcert.states import cloning, fake_density, horodecki, werner

MAX_LINE = 65536


def evidence():
    for name, ks in examples().items():
        yield "channel/" + name, certify(ks, name)
        yield "processing/" + name, processing(ks)
    yield "obstruction/transpose", transpose_obstruction()
    yield "obstruction/non-tp", non_tp()
    yield "obstruction/non-hermitian", fake_density()
    for p in (F(-1, 3), F(0), F(1, 4), F(1, 3) - F(1, 10**11), F(1, 3),
              NEAR, F(1, 2), F(3, 4), F(1)):
        yield f"werner/{p}", werner(p)
    yield "horodecki/3x3", horodecki()
    for label, x, y in (
        ("plus", (1, 0), (1, 1)),
        ("rational", (1, 0), (F(3, 5), F(4, 5))),
        ("complex", (1, 0), (3*I/5, F(4, 5))),
        ("orthogonal", (1, 0), (0, 1)),
        ("identical", (1, 0), (1, 0)),
        ("global-phase", (1, 0), (I, 0)),
    ):
        yield "cloning/" + label, cloning(x, y)
    for kind in ("ppt", "choi"):
        yield "drift/" + kind, drift(kind)


def _encode(x):
    if type(x) is Q:
        return [str(x.re), str(x.im)]
    if type(x) is F:
        return str(x)
    raise TypeError("unsupported certificate type")


def canonical(name, payload):
    record = {"id": name, "proof": payload}
    line = json.dumps(record, default=_encode, sort_keys=True,
                      separators=(",", ":"), allow_nan=False).encode("ascii") + b"\n"
    require(len(line) <= MAX_LINE, "record length limit")
    return line


def check_line(actual, name, expected):
    # Exact bytes bind types, reduced fractions, duplicate keys and field order.
    # Untrusted bytes never control dimensions, arithmetic or a JSON decoder.
    require(actual == expected, f"certificate mismatch at {name}")


def verify(stream, records):
    count = 0
    for name, payload in records:
        check_line(stream.readline(MAX_LINE + 1), name, canonical(name, payload))
        count += 1
    require(not stream.read(1), "unexpected trailing record")
    return count


def _components(a):
    for row in a:
        for z in row:
            yield z.re
            yield z.im


def _lift(a, scale):
    row = []
    for value in _components(a):
        x = value * scale
        require(x.denominator == 1, "non-integral lift")
        row.append(str(x.numerator))
    return " ".join(row)


def channel_stream(records):
    """Serialize the K, J and V projection for the independent C checker."""
    channels = [record for name, record in records if name.startswith("channel/")]
    lines = [str(len(channels))]
    for channel in channels:
        ks = channel["kraus"]
        s = lcm(*(x.denominator for k in ks for x in _components(k)))
        lines.append(f"{len(ks[0])} {len(ks)} {s}")
        lines.extend(_lift(k, s) for k in ks)
        lines.append(_lift(channel["choi"], s*s))
        lines.append(_lift(channel["isometry"], s))
    return ("\n".join(lines) + "\n").encode("ascii")
