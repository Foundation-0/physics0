"""End-to-end negative tests of the shipped certificate and verifier."""

from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib
import json
import os
import sys
import subprocess

BASE = Path(__file__).resolve().parent
CERT = BASE / "certificate"
TESTS = {
    "claim plus one numerator unit": "claim rounding",
    "beta negative": "beta or shift",
    "change exponent shift": "claim rounding",
    "lose a bond weight": "bond weight sum",
    "redistribute weights": "bond weights",
    "wrong bond endpoint": "bond topology",
    "move a site": "cluster sites",
    "duplicate site": "cluster sites",
    "wrong half turn": "entropy cut",
    "wrong marginal": "entropy cut",
    "wrong mirror": "mirror pairs",
    "nonisometric overlap": "not a lattice isometry",
    "drop overlap": "overlap count",
    "float literal": "forbidden JSON number",
    "boolean": "unsupported type",
    "duplicate key": "duplicate key",
    "drop parity sector": "missing or extra symmetry block",
    "incorrect block size": "block size",
    "corrupt one X entry": "block digest",
    "truncate B": "file length",
    "rehash degenerate eigenvector": "orthogonality C16_0",
    "rehash lowered cluster log": "nonpositive pivot C16_0",
    "rehash excessive exponential": "nonpositive pivot gap 15",
    "rehash positive exponent": "spectrum range",
}


def mutate(d, test):
    m = json.loads((CERT / "meta.json").read_bytes())

    def patch(key, b, rehash=True):
        p = d / (key + ".bin")
        p.unlink()
        p.write_bytes(b)
        if rehash:
            m["records"][key][1] = hashlib.sha256(b).hexdigest()

    if test == "claim plus one numerator unit":
        m["claim"][0] += 1
    elif test == "beta negative":
        m["beta24"] *= -1
    elif test == "change exponent shift":
        m["shift"] += 1 << 32
    elif test == "lose a bond weight":
        m["weights"][3] = [0, 1]
    elif test == "redistribute weights":
        m["weights"][:2] = [[0, 1], [1, 6]]
    elif test == "wrong bond endpoint":
        m["bonds"][1] = [1, 15]
    elif test == "move a site":
        m["sites"][0][0] += 1
    elif test == "duplicate site":
        m["sites"][1] = m["sites"][0]
    elif test == "wrong half turn":
        m["half_turn"][0] += 2
    elif test == "wrong marginal":
        m["cut"] = 14
    elif test == "wrong mirror":
        m["mirror"][:2] = [0, 1]
    elif test == "nonisometric overlap":
        q = m["overlaps"][1][1]
        q[:2] = q[:2][::-1]
    elif test == "drop overlap":
        m["overlaps"].pop()
    elif test == "boolean":
        m["weights"][0][0] = True
    elif test == "drop parity sector":
        del m["records"]["C4_1"]
    elif test == "incorrect block size":
        m["records"]["B1_0"][0] += 1
    elif test == "corrupt one X entry":
        raw = bytearray((d / "X2_0.bin").read_bytes())
        raw[8] ^= 1
        patch("X2_0", raw, False)
    elif test == "truncate B":
        patch("B11_0", (d / "B11_0.bin").read_bytes()[:-1])
    elif test.startswith("rehash"):
        raw = (d / "C16_0.bin").read_bytes()
        g = int.from_bytes(raw[:8], "little", signed=True)
        if test == "rehash degenerate eigenvector":
            raw = raw[:8] + bytes(6)
        else:
            v = {
                "rehash lowered cluster log": g - (1 << 40),
                "rehash excessive exponential": -1 << 40,
                "rehash positive exponent": 1,
            }[test]
            raw = v.to_bytes(8, "little", signed=True) + raw[8:]
        patch("C16_0", raw)
    text = json.dumps(m)
    if test == "float literal":
        text = text.replace('"cut": 15', '"cut": 15.0')
    if test == "duplicate key":
        text = '{"cut":15,' + text[1:]
    (d / "meta.json").write_text(text)


def main():
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    for test, why in TESTS.items():
        with TemporaryDirectory() as tmp:
            d = Path(tmp)
            for p in CERT.glob("*.bin"):
                (d / p.name).symlink_to(p)
            mutate(d, test)
            cmd = [
                sys.executable,
                "-I",
                "-B",
                str(BASE / "verify_kagome_exact.py"),
                str(d),
            ]
            r = subprocess.run(cmd, capture_output=True, timeout=60)
            msg = r.stdout.decode().splitlines()[-1]
            if (
                r.returncode != 1
                or r.stderr
                or not msg.startswith("FAIL ")
                or why not in msg
            ):
                raise RuntimeError((test, r.returncode, r.stdout, r.stderr))
            print(test, "| rc=1 |", msg, flush=True)
    print("Rejected", len(TESTS), "of", len(TESTS), "with empty stderr")


if __name__ == "__main__":
    main()
