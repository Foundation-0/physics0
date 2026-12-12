"""Regenerate the fixed certificate set and compare its canonical encoding."""

import argparse
import json
import sys
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
from maxwell import lorentz, scattering, tmz, yee

DATA = ROOT / "data" / "certificates.jsonl"


def require(ok, row):
    if not ok:
        raise ArithmeticError(f"invalid certificate {row['id']}")


def check_laws(rows):
    """Enforce physical claims before either writing or comparing bytes."""
    for r in rows:
        kind = r["kind"]
        if kind == "yee":
            require(r["energy"] == r["final_energy"] and
                    r["energy_residual"] == r["div_residual"] == r["curl_residual"] == "0" and
                    r["div_initial"] == ("1" if r["id"] == "yee-monopole" else "0"), r)
        elif kind == "cfl":
            u, v = Q(r["s2"]), Q(r["amplitude"])
            require(Q(r["discriminant"]) == 16*u*(u-1), r)
            require({"inside": 0 < u < 1 and v*v*(1-u) <= 1,
                     "edge": u == 1 and v == 257,
                     "outside": u > 1 and v > 10**6}[r["regime"]], r)
        elif kind == "drift":
            require(all(float.fromhex(r[key]) > 0 for key in ("energy_residual", "div_residual")), r)
        elif kind == "lorentz":
            c = Q(r["c"])
            for suffix in ("", "_prime"):
                e = list(map(Q, r["e"+suffix].split(",")))
                b = list(map(Q, r["b"+suffix].split(",")))
                require(sum((x-c*y)*(x+c*y) for x, y in zip(e, b, strict=True)) == Q(r["i1"]), r)
                require(sum(x*y for x, y in zip(e, b, strict=True)) == Q(r["i2"]), r)
        elif kind == "invalid-boost":
            require(abs(Q(r["beta"])) >= 1 and r["outcome"] == "rejected", r)
        elif kind == "guide":
            require(Q(r["kc2"]) + Q(r["kz2"]) == Q(r["k2"]) and
                    Q(r["kc2"]) * Q(r["c"])**2 == 4 * Q(r["fc2"]), r)
        elif kind == "port":
            if r["id"] in ("port-gain", "port-forged"):
                require(r["lossless"] == r["passive"] == 0, r)
            else:
                require(r["passive"] and r["lossless"] == (r["id"] != "port-attenuator")
                        and r["reciprocal"] == (r["id"] != "port-gyrator"), r)
        elif kind == "partial":
            x, y = map(Q, r["coefficient"].split(","))
            require(r["passive"] == ((2*x-1)**2 + 4*y*y <= 1), r)
            if r["passive"]:
                for name in ("absorption", "scattering"):
                    require(0 <= Q(r[name]) <= Q(r[name+"_bound"]), r)
        elif kind == "tmz":
            require(r["div_max"] == 0, r)
        else:
            raise ValueError("unknown record family")


def generate():
    rows = yee.records() + lorentz.records() + scattering.records() + tmz.records()
    if len({r["id"] for r in rows}) != len(rows):
        raise ValueError("duplicate record ID")
    check_laws(rows)
    return rows


def encode(row):
    return (json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode("ascii")


def verify(stream, expected):
    """Fail closed on any deviation. Never parse numbers or fields from the input."""
    for index, row in enumerate(expected, 1):
        canonical = encode(row)
        if stream.readline(len(canonical) + 1) != canonical:
            raise ValueError(f"line {index} differs from regenerated {row['id']}")
    if stream.read(1):
        raise ValueError("unexpected trailing data")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    task = parser.add_mutually_exclusive_group()
    task.add_argument("--write", action="store_true", help="replace the checked-in data")
    task.add_argument("--check", type=Path, default=DATA, help="verify an alternative file")
    args = parser.parse_args()
    rows = generate()
    if args.write:
        DATA.write_bytes(b"".join(map(encode, rows)))
    try:
        with args.check.open("rb") as stream:
            verify(stream, rows)
    except (OSError, ValueError) as error:
        raise SystemExit(str(error)) from error
    counts = Counter(row["kind"] for row in rows)
    print(f"{len(rows)} records verified")
    print(" ".join(f"{name}={n}" for name, n in sorted(counts.items())))


if __name__ == "__main__":
    main()
