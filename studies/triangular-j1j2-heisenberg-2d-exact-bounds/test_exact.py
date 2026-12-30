"""Auxiliary exact cross-checks, independent of search code."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from struct import pack
from math import comb
from ast import parse, walk, Assert, Constant, BinOp, Div, Name
import triangular as T
from verify_handoff import need, read_json


def scalar_gram():
    count = 0
    for n in (1, 2, 3, 31, 32, 33, 63, 64, 65, 128):
        cols = [
            [
                ((i + 1) * (j + 3) * 123456789197 % ((1 << 42) - 2)) - (1 << 41) + 1
                if i != j
                else (1 << 41) - j - 1
                for i in range(j + 1)
            ]
            for j in range(n)
        ]
        raw = b"".join(pack("<q", v) for c in cols for v in c)
        p, A = T.gram(raw, n)
        need(p == min(c[-1] for c in cols), "packed root")
        for i, x in enumerate(A):
            y = x + T.bias(i + 1)
            for j in range(i + 1):
                want = sum(c[i] * c[j] for c in cols[i:])
                need((y & T.MASK) - T.BIAS == want, "packed Gram lane")
                count += 1
                y >>= T.BITS
    print(count, "signed packed lanes match scalar dot products")


def direct_word(s, w):
    for a, b in w:
        if (s >> a ^ s >> b) & 1:
            s ^= (1 << a) | (1 << b)
    return s


def act(data):
    # Compare bit-permutation lanes to direct swap actions. Expand full
    # signed bra and ket separately for selected diagonal and off-diagonal entries.
    bs = T.spaces()
    count = 0
    for c in data["cases"]:
        E = T.unpack_terms(c["terms"])
        columns, weights = T.prepare(E)
        for s in [1 << k for k in range(16)] + [65535, 12345, 11111, 44444]:
            need(
                list(T.images(s, columns, len(E))) == [direct_word(s, w) for w in E],
                "action",
            )
        for i, vs in enumerate(bs):
            g, b = c["g16"], c["b"]
            M = T.matrix(vs, E, g, b)
            for j in range(4):
                r = next(M)
                if j != 3:
                    continue
                v = vs[j]
                y = {}
                for s, t in v.items():
                    for w, x in E.items():
                        u = direct_word(s, w)
                        y[u] = y.get(u, 0) + x * t
                    y[s] = y.get(s, 0) - t * (3 * T.DEN * (16 + g) // 64 + 64 * b)
                need(
                    r
                    == [
                        sum(t * y.get(s, 0) for s, t in u.items()) for u in vs[: j + 1]
                    ],
                    "bra ket",
                )
                need(
                    all(
                        sum(t * y.get(s, 0) for s, t in u.items()) == 0
                        for l, other in enumerate(bs)
                        if l != i
                        for u in other
                    ),
                    "cross-sector",
                )
                count += 1
    print(
        count,
        "independent block expansions, all cross-sector entries in those rows zero",
    )


def lifts():
    for L in range(4, 15):
        D = {(i * x % L, i * y % L) for x, y in T.NN | T.NNN for i in (-1, 1)}
        need(len(D) == 12, "torus bonds")
        need(
            all(len({(x % L, y % L) for x, y in pts}) == 16 for pts in T.FORMS),
            "torus sites",
        )
    for m in range(9):
        need(
            sum(comb(16, i) - (comb(16, i - 1) if i else 0) for i in range(m + 1))
            == comb(16, m),
            "central multiplicities",
        )
    print("periodic embeddings L = 4 through 14 and spin multiplicities OK")


def static():
    files = [
        "triangular",
        "verify_handoff",
        "verify_triangular_exact",
        "claims",
        "check_ceilings",
    ]
    for p in files:
        for n in walk(parse(Path(__file__).with_name(p + ".py").read_text())):
            need(not isinstance(n, Assert), "assert node")
            if isinstance(n, BinOp) and isinstance(n.op, Div):
                # pathlib overloads slash to join file names.
                need(
                    p == "verify_triangular_exact"
                    and isinstance(n.left, Name)
                    and n.left.id in {"ROOT", "CERT"},
                    "numeric true division",
                )
            if isinstance(n, Constant):
                need(
                    type(n.value) in (int, str, bytes, type(None), bool),
                    "unexpected literal",
                )
    print("static checks on", len(files), "modules OK")


if __name__ == "__main__":
    static()
    scalar_gram()
    lifts()
    act(read_json((Path(__file__).parent / "certificate/meta.json").read_bytes()))
    print("PASS")
