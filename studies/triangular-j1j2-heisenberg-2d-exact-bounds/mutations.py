"""Adversarial tests. Changes stay in memory. Only intentional guard failures count."""

import sys
from pathlib import Path
from copy import deepcopy
from struct import pack_into, unpack_from
from operator import setitem

sys.path.insert(0, str(Path(__file__).resolve().parent))
import verify_triangular_exact as V
import triangular as T
import verify_handoff as H

passed = []


def attack(name, reason, f, *args):
    try:
        f(*args)
    except ValueError as err:
        if str(err) != reason:
            raise
        print("REJECT", name, "|", reason, flush=True)
        passed.append(name)
        return
    raise RuntimeError("accepted " + name)


def main():
    raw = (V.CERT / "meta.json").read_bytes()
    listing = (V.ROOT / "CERTIFICATE_SHA256SUMS").read_bytes()
    data = V.header(raw, listing)
    bs = T.spaces()
    T.audit_basis(bs)
    ops = V.validate(data, bs)
    attack(
        "metadata appended whitespace", "metadata digest", V.header, raw + b" ", listing
    )
    attack(
        "metadata hash in manifest",
        "certificate manifest",
        V.header,
        raw,
        b"x" + listing[1:],
    )
    attack(
        "missing binary from manifest",
        "certificate manifest",
        V.header,
        raw,
        listing[: listing.rfind(b"\n", 0, -1) + 1],
    )
    for text, msg in [
        (b'{"a":9,"a":2}', "duplicate key"),
        (b"1e-4", "noninteger literal"),
        (b"NaN", "noninteger literal"),
        (b"true", "integer or string required"),
    ]:
        attack("JSON " + text.decode(), msg, H.read_json, text)
    # Bypass the pinned metadata digest, exercising the algebraic guards.
    for g in V.G:
        test = deepcopy(data)
        test["cases"][g]["b"] += 1
        attack("bound +1 at g16=" + str(g), "pinned endpoint", V.validate, test, bs)

    def edit(name, msg, fun):
        test = deepcopy(data)
        fun(test, test["cases"][0])
        attack(name, msg, V.validate, test, bs)

    edit("smaller L0", "header", lambda d, c: setitem(d, "L0", 3))
    edit("coefficient scale", "header", lambda d, c: setitem(d, "den", T.DEN + 1))
    edit("repeated site", "header", lambda d, c: setitem(d["sites"], 1, d["sites"][0]))
    edit("lost coupling", "case count", lambda d, c: d["cases"].pop())
    edit("lost sector", "block coverage", lambda d, c: c["blocks"].pop())
    edit(
        "duplicate sector",
        "sector reconstruction",
        lambda d, c: setitem(c["blocks"], 1, c["blocks"][0]),
    )
    edit(
        "basis hash",
        "sector reconstruction",
        lambda d, c: setitem(c["blocks"][1], "basis", "0" * 64),
    )
    edit(
        "wrong dimension",
        "sector reconstruction",
        lambda d, c: setitem(c["blocks"][1], "n", 3),
    )
    edit(
        "duplicated word",
        "canonical orbit",
        lambda d, c: c["terms"].append(c["terms"][0]),
    )
    edit("same endpoint", "word format", lambda d, c: setitem(c["terms"][0], 1, [2, 2]))
    edit("alien site", "word format", lambda d, c: setitem(c["terms"][0], 1, [0, 16]))
    edit(
        "product with overlap",
        "word format",
        lambda d, c: setitem(c["terms"][0], 1, [0, 1, 1, 3]),
    )
    for g, k, reason, kind in [
        (0, 1, "J1 drift", T.NN),
        (2, 1, "J2 drift", T.NNN),
        (0, 1, "long-range drift", None),
        (0, 2, "exchange product drift", None),
        (2, 3, "exchange product drift", None),
        (0, 4, "exchange product drift", None),
    ]:
        E = ops[g].copy()
        for w in E:
            a, b = w[0]
            d = T.displacement(T.SITES[a], T.SITES[b])
            if len(w) == k and (
                k > 1 or (d in kind if kind else d not in T.NN | T.NNN)
            ):
                break
        else:
            raise RuntimeError("missing target")
        for v in T.orbit(w):
            E[v] += 1
        attack(reason + " degree " + str(k), reason, T.conservation, E, g)
    E = ops[0].copy()
    singles = [
        w
        for w in E
        if len(w) == 1 and T.displacement(*(T.SITES[i] for i in w[0])) in T.NN
    ]
    E[singles[0]] += 1
    E[singles[1]] -= 1
    attack("preserve bond total, break symmetry", "word symmetry", T.audit_symmetry, E)
    for j in range(3):
        ch = deepcopy(data["chords"])
        ch[j][j % 2] += 1
        attack("chord " + str(j), "chord endpoints", V.envelope, data["cases"], ch)
    attack(
        "truncate envelope",
        "chord count",
        V.envelope,
        data["cases"],
        data["chords"][:2],
    )
    bad = deepcopy(bs)
    bad[1][0] = bad[0][0].copy()
    attack("nonorthogonal vector", "basis orthogonality", T.audit_basis, bad)
    bad = deepcopy(bs)
    bad[0][1] = bad[0][0].copy()
    attack("duplicate orbit", "orbit basis", T.audit_basis, bad)
    bad = deepcopy(bs)
    bad[-1].pop()
    attack("incomplete basis", "basis completeness", T.audit_basis, bad)
    c = data["cases"][1]
    rec = c["blocks"][5]
    n = rec["n"]
    blob = (V.CERT / "g1_s5.bin").read_bytes()
    V.check_blob(blob, rec)
    attack("truncate binary", "block length", V.check_blob, blob[:-1], rec)
    attack("append binary", "block length", V.check_blob, blob + b"\x00", rec)
    attack(
        "bit flip in factor",
        "block digest",
        V.check_blob,
        blob[:-1] + bytes([blob[-1] ^ 1]),
        rec,
    )
    for j, mode in ((0, "negative"), (2, "zero"), (35, "overflow")):
        new = bytearray(blob)
        off = 8 * (j * (j + 1) // 2 + j)
        x = unpack_from("<q", blob, off)[0]
        pack_into(
            "<q", new, off, {"negative": -x, "zero": 0, "overflow": 1 << 41}[mode]
        )
        attack(
            "pivot " + mode,
            "factor range" if mode == "overflow" else "nonpositive pivot",
            T.gram,
            new,
            n,
        )
    # A valid digest and legal entry range. The full Gram residual must reject it.
    new = bytearray(blob)
    pack_into("<q", new, 8, 1 << 40)
    V.check_blob(new, dict(rec, sha256=V.digest(new)))
    attack(
        "rehash changed off-diagonal",
        "Cholesky residual not strictly diagonally dominant",
        T.check_factor,
        new,
        n,
        T.matrix(bs[5], ops[1], 1, c["b"]),
    )
    # Single-unit changes may preserve the PSD inequality. Reject them on
    # the exact root and division recurrences even when the digest is reset.
    for offset, name in [(0, "pivot"), (8, "division")]:
        new = bytearray(blob)
        x = unpack_from("<q", new, offset)[0]
        pack_into("<q", new, offset, x + 1)
        V.check_blob(new, dict(rec, sha256=V.digest(new)))
        attack(
            "rehashed unit " + name + " change",
            "integer Cholesky " + name + " recurrence",
            T.check_factor,
            new,
            n,
            T.matrix(bs[5], ops[1], 1, c["b"]),
        )
    attack(
        "bound +1 bypass pins",
        "integer Cholesky pivot recurrence",
        T.check_factor,
        blob,
        n,
        T.matrix(bs[5], ops[1], 1, c["b"] + 1),
    )
    hand = H.read_json((V.ROOT / "lean_handoff.json").read_bytes())
    for name, field in [
        ("handoff wrong LDL", "D"),
        ("handoff wrong root", "L"),
        ("handoff wrong action", "M"),
        ("handoff wrong vector", "basis"),
    ]:
        test = deepcopy(hand)
        block = test["cases"][0]["blocks"][0]
        if field == "D":
            block[field][0] += 1
        elif field == "basis":
            block[field][0][0][1] *= -1
        else:
            block[field][0][0] += 1
        attack(
            name,
            dict(D="pivot", L="pivot", M="matrix", basis="basis")[field],
            H.check,
            test,
        )
    T.need(len(passed) == len(set(passed)) >= 24, "mutation count")
    print("PASS", len(passed), "of", len(passed), "rejected")


if __name__ == "__main__":
    main()
