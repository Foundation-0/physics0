#!/usr/bin/env python3
"""Replay the frozen integer certificate with only the Python standard library."""

import sys
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from multiprocessing import get_context

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import triangular as T
from verify_handoff import read_json, need
from claims import CLAIMS, META_SHA

G = (0, 1, 2, 3)
BILLION = 10**9
CERT = ROOT / "certificate"


def digest(raw):
    return sha256(raw).hexdigest()


def manifest(data, meta_hash):
    rows = [meta_hash + "  certificate/meta.json"]
    for g, c in zip(G, data["cases"]):
        for i, r in enumerate(c["blocks"]):
            rows.append(
                r["sha256"] + "  certificate/g" + str(g) + "_s" + str(i) + ".bin"
            )
    return ("\n".join(rows) + "\n").encode("ascii")


def header(raw, listing):
    need(digest(raw) == META_SHA, "metadata digest")
    c = read_json(raw)
    need(manifest(c, META_SHA) == listing, "certificate manifest")
    return c


def envelope(cases, chords):
    need(len(chords) == 3, "chord count")
    prev = None
    for i, (l, r) in enumerate(zip(cases, cases[1:])):
        g, h = F(l["g16"], 16), F(r["g16"], 16)
        a, b = F(l["b"], BILLION), F(r["b"], BILLION)
        need((g, h) == (F(i, 16), F(i + 1, 16)), "interval partition")
        m, z = chords[i]
        slope, offset = F(m, BILLION), F(z, BILLION)
        need(slope * g + offset == a and slope * h + offset == b, "chord endpoints")
        need(prev is None or prev >= slope, "nonconcave polygon")
        prev = slope


def validate(data, bs):
    need(
        set(data) == {"format", "L0", "den", "shift_bits", "sites", "cases", "chords"}
        and [data["format"], data["L0"], data["den"], data["shift_bits"]]
        == ["triangular-1", T.L0, T.DEN, T.SHIFT_BITS]
        and data["sites"] == list(map(list, T.SITES)),
        "header",
    )
    T.check_geometry()
    need(len(data["cases"]) == len(G) == len(CLAIMS), "case count")
    out = []
    for g, b, c in zip(G, CLAIMS, data["cases"]):
        need(
            set(c) == {"g16", "b", "blocks", "terms", "displacements"}
            and (c["g16"], c["b"]) == (g, b),
            "pinned endpoint",
        )
        E = T.unpack_terms(c["terms"])
        need(T.conservation(E, g) == c["displacements"], "translation counts")
        need(len(c["blocks"]) == len(bs) == 8, "block coverage")
        for i, (v, rec) in enumerate(zip(bs, c["blocks"])):
            need(
                set(rec) == {"sector", "n", "basis", "sha256"}
                and rec["sector"] == list(T.SIGNS[i])
                and rec["n"] == len(v)
                and rec["basis"] == T.basis_hash(v),
                "sector reconstruction",
            )
        out.append(E)
    envelope(data["cases"], data["chords"])
    return out


def check_blob(raw, rec):
    need(len(raw) == 4 * rec["n"] * (rec["n"] + 1), "block length")
    need(digest(raw) == rec["sha256"], "block digest")


def batch_job(key):
    g, lo, hi = key
    return T.batch_rows(caches[g], lo, hi, g, data["cases"][g]["b"])


def job(key):
    g, i, triangle = key
    c = data["cases"][g]
    v = bs[i]
    rec = c["blocks"][i]
    raw = (CERT / f"g{g}_s{i}.bin").read_bytes()
    check_blob(raw, rec)
    p, m = T.check_factor(raw, len(v), T.decode(triangle, len(v)))
    return i, len(v), p, m


def main():
    global bs, data, ops, caches
    need(len(sys.argv) == 1, "usage: verify_triangular_exact.py")
    data = header(
        (CERT / "meta.json").read_bytes(),
        (ROOT / "CERTIFICATE_SHA256SUMS").read_bytes(),
    )
    need(
        {p.name for p in CERT.glob("*.bin")}
        == {f"g{g}_s{i}.bin" for i in range(8) for g in G},
        "file coverage",
    )
    bs = T.spaces()
    T.audit_basis(bs)
    ops = validate(data, bs)
    print("ASTRA-12 triangular J1-J2, periodic L >=", T.L0, "and thermodynamic limit")
    print("D2 x reversal, weight 8, sector dimensions", list(map(len, bs)), flush=True)
    caches = [T.batch_setup(bs, E) for E in ops]
    with get_context("fork").Pool(4) as pool:
        for g, c in enumerate(data["cases"]):
            pieces = pool.map(
                batch_job,
                [(g, j, j + 64) for j in range(0, len(bs[0]), 64)],
                chunksize=1,
            )
            jobs = [(g, i, b"".join(p[i] for p in pieces)) for i in range(8)]
            del pieces
            out = pool.map(job, jobs, chunksize=1)
            del jobs
            need([i for i, n, p, m in out] == list(range(8)), "job coverage")
            counts = [sum(len(w) == k for w in ops[g]) for k in range(1, 5)]
            print(
                "g",
                F(g, 16),
                "words by degree",
                counts,
                "zero sums",
                c["displacements"],
            )
            print(
                "pivots",
                sum(n for i, n, p, m in out),
                "min root",
                min(p for i, n, p, m in out),
                "min DD margin",
                min(m for i, n, p, m in out),
                "bound",
                F(c["b"], BILLION),
                flush=True,
            )
    for i, (m, z) in enumerate(data["chords"]):
        print(
            "segment",
            F(i, 16),
            F(i + 1, 16),
            "slope",
            F(m, BILLION),
            "intercept",
            F(z, BILLION),
        )
    print("PASS all four exact translation identities, positive blocks and envelope")


if __name__ == "__main__":
    main()
