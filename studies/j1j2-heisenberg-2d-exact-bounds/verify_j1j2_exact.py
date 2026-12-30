"""Integer verifier. Run python3 -I -B verify_j1j2_exact.py [certificate].
All local imports are verifier source in this directory. The supplied data directory
is never on the import path in isolated mode.
"""

import sys
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
from collections import Counter
import json

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import angular as ang
import verify_handoff as hand
import exact_core as core
from angular import need

# One four-site plaquette per translate. The last pair is the other diagonal.
STENCIL = [
    [0, 1, 1, 2],
    [2, 3, 1, 2],
    [0, 2, 1, 2],
    [1, 3, 1, 2],
    [0, 3, 1, 1],
    [2, 1, 1, 1],
]
L0 = 6


def pair(t):
    return [t.numerator, t.denominator]


def hashhex(v):
    return sha256(v).hexdigest()


def enc(v):
    return json.dumps(v, separators=(",", ":"), sort_keys=True).encode()


def basis_info(data):
    R, H, T, P, D, V, bs, ix = data
    return dict(
        rings=[list(r) for r in R],
        outer=[list(r) for r in P],
        sectors=[[list(i), len(v), hashhex(enc(v))] for i, v in bs.items()],
        ring_hash=hashhex(
            enc(
                [
                    [list(w), n, [[list(k), hand.vec(v)] for k, v in X.items()]]
                    for w, n, X in ang.ring()
                ]
            )
        ),
    )


def endpoints(c):
    b = {s: F(a, d) for s, (g, a, d) in core.CASES.items()}
    b["right"] = F(c["shift"], c["den"]) + (1 - F(c["s"], c["den"])) * b["half"]
    return [
        [pair(g), pair(b[s])]
        for g, s in [
            (F(0), "square"),
            (F(2, 5), "left"),
            (F(1, 2), "half"),
            (F(3, 5), "right"),
        ]
    ]


def chords(points):
    out = []
    for (p, u), (q, v) in zip(points, points[1:]):
        a, b, x, y = map(lambda k: F(*k), (p, q, u, v))
        need(a < b, "increasing ratios")
        m = (y - x) / (b - a)
        r = x - m * a
        need(m * a + r == x and m * b + r == y, "chord endpoints")
        # Barycentric weights as affine functions on [a,b].
        need(
            (b - a) / (b - a) == 1 and (x * b - y * a) / (b - a) == r,
            "barycentric intercept",
        )
        out.append([p, q, pair(m), pair(r)])
    need(all(F(*x[2]) >= F(*y[2]) for x, y in zip(out, out[1:])), "chord concavity")
    return out


def geometry(c):
    need(c["L0"] == L0 and c["half_shape"] == [3, 6], "lattice sizes")
    sites = [(0, 0), (1, 0), (0, 1), (1, 1)]
    need(len(c["stencil"]) == 6, "plaquette size")
    for g in (F(0), F(2, 5), F(1, 2), F(3, 5)):
        sums = Counter()
        for a, b, num, den in c["stencil"]:
            need(0 <= a < b < 4 or (a, b) == (2, 1), "plaquette edge")
            x, y = sites[a]
            u, v = sites[b]
            sums[u - x, v - y] += F(num, den) * (g if x != u and y != v else 1)
        need(
            dict(sums) == {(1, 0): 1, (0, 1): 1, (1, 1): g, (1, -1): g},
            "translated bond sum",
        )
    need(c["stencil"] == STENCIL, "plaquette weights")
    for g, _, _ in core.CASES.values():
        need(0 <= 2 * g <= 10, "reflection range")
        # In units of 1/10, check the 6 by 6 torus and both crossing seams.
        J = {}
        for x in range(6):
            for y in range(6):
                for (a, b), t in (
                    ((0, 1), 10),
                    ((1, 0), 10),
                    ((1, 1), g),
                    ((1, -1), g),
                ):
                    edge = tuple(sorted(((x, y), ((x + a) % 6, (y + b) % 6))))
                    need(edge not in J, "duplicate torus edge")
                    J[edge] = t
        need(
            len(J) == 144 and sum(J.values()) == 72 * (10 + g),
            "torus bond multiplicities",
        )
        h = {}
        K = {}
        for ((x, y), (u, v)), t in J.items():
            if u < 3:
                h[(x, y), (u, v)] = t
                need(
                    J[tuple(sorted(((5 - x, y), (5 - u, v))))] == t, "inner reflection"
                )
            elif x < 3:
                K[(x, y), (5 - u, v)] = t
        inside = {}
        for x in range(3):
            for y in range(6):
                inside[tuple(sorted(((x, y), (x, (y + 1) % 6))))] = 10
                if x < 2:
                    for j in (-1, 0, 1):
                        inside[(x, y), (x + 1, (y + j) % 6)] = g if j else 10
        need(h == inside and len(h) == 54, "inner-ring topology")
        W = [
            [10 if i == j else g if (i - j) % 6 in (1, 5) else 0 for i in range(6)]
            for j in range(6)
        ]
        expect = {
            ((x, y), (x, (y + j) % 6)): W[y][(y + j) % 6]
            for x in (0, 2)
            for y in range(6)
            for j in (-1, 0, 1)
        }
        need(K == expect, "two reflected seams")
        U = []
        for (d, p), w in zip(ang.channels(), (10 + 2 * g, 10 - 2 * g, 10 - g, 10 + g)):
            for f, n in enumerate(ang.weights(d)):
                v = [
                    p**y * (1 if d == ang.A else ((2, -1, -1), (0, -3, 3))[f][y % 3])
                    for y in range(6)
                ]
                need(
                    w >= 0
                    and [sum(x * z for x, z in zip(r, v)) for r in W]
                    == [w * x for x in v],
                    "Fourier eigenvalue",
                )
                need(
                    sum(x * x for x in v) == n * (6 if d == ang.A else 12),
                    "Fourier norm",
                )
                need(
                    all(sum(x * y for x, y in zip(v, u)) == 0 for u in U),
                    "Fourier orthogonality",
                )
                U.append(v)
        need(len(U) == 6, "Fourier completeness")


def semantic(c):
    need(
        set(c)
        == set(
            "format L0 half_shape stencil basis bits cases records local points chords".split()
        ),
        "metadata schema",
    )
    need(
        c["format"] == "J1J2-SOS-1"
        and c["bits"] == [core.LP, core.PREC, core.SCALE, core.BITS],
        "format",
    )
    geometry(c)
    need(c["cases"] == {k: list(v) for k, v in core.CASES.items()}, "targets")
    data = ang.prepare()
    need(c["basis"] == basis_info(data), "basis reconstruction")
    bs = data[-2]
    need(
        len(bs) == 105
        and max(map(len, bs.values())) == 1130
        and sum(map(len, bs.values())) == 32420,
        "sector sizes",
    )
    need(set(c["records"]) == set(core.CASES), "point coverage")
    for key, rs in c["records"].items():
        need(set(rs) == {core.label(key, i) for i in bs}, "block coverage")
        for i, rows in bs.items():
            r = rs[core.label(key, i)]
            need(
                set(r) == set("n sha256 gram trace min".split())
                and len(rows) == r["n"],
                "block dimensions",
            )
            need(
                0 < r["min"] <= 1 << 45 and 0 < r["trace"] <= 1 << 90, "pivot metadata"
            )
    u = c["local"]
    need(
        set(u) == set("n den s coeff shift records".split()) and u["n"] == 16,
        "cluster metadata",
    )
    need(
        (u["den"], u["s"], u["shift"]) == (10000000, 9259308, -4907560),
        "local energy shift",
    )
    hand.cluster_edges(16, u["coeff"], u["den"], u["s"])
    need(
        set(u["records"]) == {"local" + str(j) for j in range(10)},
        "local block coverage",
    )
    for j, (sig, vs) in enumerate(hand.spaces(16)):
        r = u["records"]["local" + str(j)]
        need(
            set(r) == {"n", "sector", "sha256"}
            and r["sector"] == list(sig)
            and r["n"] == len(vs),
            "D4 basis labels",
        )
    need(c["points"] == endpoints(u), "claimed bounds")
    need(c["chords"] == chords(c["points"]), "chord coefficients")
    need(
        F(*c["points"][2][1]) > F(-506, 1000) > F(-510813, 1000000) > F(-10451, 20000),
        "flagship comparisons",
    )
    need(F(*c["points"][0][1]) > F(-4307, 6250), "square comparison")
    # Conservative operator-norm allowances. All quantities below are exact.
    T = 9
    delta = F(1, 1 << 35)
    eta = F(1, 1 << 19)
    w = 1 << 22
    init = (2 * delta + F(1, core.RAD)) * w + (2 * 33 + 26) * eta
    term = (2 * T + 1) * delta * w + (T + 1) ** 2 * eta + (T + 1) * eta
    need(init + 48 * term < F(1, 4), "cone error budget")
    need(
        (2 * 32 + 25 + 18) * w * 20 * core.RAD * core.UNIT + 50 * core.RAD * core.UNIT
        < core.SIGN,
        "packed range",
    )


def inventory(c):
    rs = dict(c["local"]["records"])
    for v in c["records"].values():
        rs.update(v)
    return {k + ".bin": v for k, v in rs.items()}


def audit(path):
    raw = (path / "meta.json").read_bytes()
    c = hand.read_json(raw)
    semantic(c)
    h = {"meta.json": hashhex(raw)}
    for k, r in inventory(c).items():
        data = (path / k).read_bytes()
        need(len(data) == 4 * r["n"] * (r["n"] + 1), "factor length " + k)
        h[k] = hashhex(data)
        need(h[k] == r["sha256"], "factor hash " + k)
    manifest = "".join(h[k] + "  " + k + "\n" for k in sorted(h))
    need(
        (path / "CERTIFICATE_SHA256SUMS").read_bytes() == manifest.encode(),
        "certificate manifest",
    )
    return c, h["meta.json"]


def main():
    need(
        sys.byteorder == "little" and len(sys.argv) <= 2,
        "little-endian Python, optional certificate path",
    )
    p = Path(sys.argv[1]) if len(sys.argv) == 2 else ROOT / "certificate"
    c, h = audit(p)
    print("Square-lattice spin-1/2 J1-J2  L >= 6  J1=1")
    print("metadata SHA-256", h)
    print(
        "Plaquette sums, reflection seams, ring channels and envelope checked",
        flush=True,
    )
    core.verify_local(p, c["local"])
    for key in core.CASES:
        core.verify_case(p, key, c["records"][key])
    for g, b in c["points"]:
        print("g", F(*g), "e >=", F(*b))
    for a, b, m, r in c["chords"]:
        print("interval", F(*a), F(*b), "slope", F(*m), "intercept", F(*r))
    print("PASS")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("FAIL", str(exc))
        sys.exit(1)
