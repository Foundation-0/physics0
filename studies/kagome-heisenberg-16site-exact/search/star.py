"""Numerical search for a 12-spin integer SOS handoff, no entropy terms."""

import os

if os.environ.get("CUDA_VISIBLE_DEVICES") != "":
    raise RuntimeError("CPU only")
from itertools import combinations
from collections import defaultdict
import math, json
import numpy as np
import scipy.optimize as so
import scipy.sparse as sp
import scipy.linalg as sl

r = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
C = r + [(x + u, y + v) for (x, y), (u, v) in zip(r, r[1:] + r[:1])]


def move(p, a, b):
    x, y = p
    if b:
        x, y = x + y, -y
    for _ in range(a):
        x, y = -y, x + y
    return x, y


def orbit(w):
    forms = []
    for i in range(12):
        z = [[move(C[k], i % 6, i // 6) for k in p] for p in w]
        a, b = min(sum(z, []))
        forms.append(
            tuple(
                sorted(
                    tuple(sorted((x - a + a % 2, y - b + b % 2) for x, y in p))
                    for p in z
                )
            )
        )
    return min(forms)


def setw(w):
    return tuple(sorted(tuple(sorted(C.index(x) for x in p)) for p in w))


def star(w):
    return sorted(
        set(
            setw([[move(C[k], i % 6, i // 6) for k in p] for p in w]) for i in range(12)
        )
    )


def terms():
    pairs = list(combinations(range(12), 2))
    seen = set()
    groups = defaultdict(list)
    for w in [(p,) for p in pairs] + [
        (p, q) for p, q in combinations(pairs, 2) if len(set(p + q)) == 4
    ]:
        if w in seen:
            continue
        g = star(w)
        seen.update(g)
        groups[orbit(w)].append(g)
    target = orbit(((0, 1),))
    groups = {k: v for k, v in groups.items() if k == target or len(v) > 1}
    return groups, target


def basis():
    states = [i for i in range(4096) if i.bit_count() == 6]
    ids = {s: j for j, s in enumerate(states)}
    U = []
    for j in range(12):
        p = [C.index(move(x, j % 6, j // 6)) for x in C]
        U.append(
            np.eye(len(ids))[
                :,
                [
                    ids[sum(((s >> i) & 1) << a for i, a in enumerate(p))]
                    for s in states
                ],
            ]
        )
    out = []
    # Symmetric and antisymmetric half-turn and reflection sectors.
    for k in (1, -1):
        for m in (1, -1):
            for q in (1, -1):
                P = (
                    sum(
                        (k ** (i % 6))
                        * m ** (i // 6)
                        * u
                        * (1 if q == 1 else (2 if i % 3 == 0 else -1))
                        for i, u in enumerate(U)
                    )
                    / 12
                )
                if q < 0 and m < 0:
                    continue
                # One reflection sector suffices for the paired 2D irreps.
                ix = np.arange(len(ids))
                done = set()
                B = []
                for j in ix:
                    if j in done:
                        continue
                    o = sorted({np.argmax(u[:, j]) for u in U})
                    done.update(o)
                    w, v = np.linalg.eigh(P[np.ix_(o, o)])
                    for x in v[:, w > 0.5].T:
                        b = np.zeros(len(ids))
                        b[o] = x
                        B.append(b)
                out.append((np.array(B).T, 2 if q < 0 else 1))
    return states, ids, out


def main():
    groups, target = terms()
    states, ids, B = basis()

    def op(g):
        y = []
        for w in g:
            for s in states:
                for i, j in w:
                    if (s >> i ^ s >> j) & 1:
                        s ^= (1 << i) | (1 << j)
                y.append(ids[s])
        n = len(states)
        return sp.coo_matrix(
            (np.full(len(y), 1 / len(g)), (y, np.tile(np.arange(n), len(g)))),
            shape=(n, n),
        ).tocsr()

    A = op(groups[target][0]) - 0.5 * sp.eye(len(ids))
    D = [op(g) - op(gs[0]) for gs in groups.values() for g in gs[1:]]
    T = [(v.T @ (A @ v), np.array([v.T @ (d @ v) for d in D]), mult) for v, mult in B]
    print("variables", len(D), "blocks", [(len(a), m) for a, f, m in T], flush=True)

    def obj(x, t):
        levels = []
        for a, f, m in T:
            H = a + np.tensordot(x, f, axes=1)
            w, v = sl.eigh(H, check_finite=False, driver="evd")
            levels.append((w, v, f, m))
        mn = min(w[0] for w, *_ in levels)
        z = sum(m * np.exp((mn - w) / t).sum() for w, v, f, m in levels)
        grad = (
            sum(
                np.tensordot(f, (v * (m * np.exp((mn - w) / t))) @ v.T, axes=2)
                for w, v, f, m in levels
            )
            / z
        )
        return t * np.log(z) - mn, -grad

    x = np.zeros(len(D))
    for t in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7):
        result = so.minimize(
            obj,
            x,
            args=(t,),
            jac=True,
            method="L-BFGS-B",
            options={"maxiter": 120, "ftol": 1e-14},
        )
        x = result.x
        print(t, -result.fun, result.nit, x, flush=True)
    fac = 12 * 10**7
    a = iter([int(round(v * 10**7)) for v in x])
    words = []
    for k, gs in groups.items():
        coeff = [next(a) for g in gs[1:]]
        coeff.insert(0, (10**7 if k == target else 0) - sum(coeff))
        for g, b in zip(gs, coeff):
            for w in g:
                if b:
                    words.append([12 * b // len(g), w])
    lower = math.floor((-result.fun - 3e-7) * 10**7) * 12
    print("rounded", lower, fac, lower / fac, "terms", len(words))
    with open(".work/star.json", "w") as out:
        json.dump(dict(sites=C, scale=fac, lower=lower, terms=words), out)


if __name__ == "__main__":
    main()
