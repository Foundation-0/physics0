#!/usr/bin/env python3
"""Exact finite checks. Only the sibling Lean source is needed."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import re


class Rejected(ValueError):
    pass


def require(test, code):
    if not test:
        raise Rejected(code)


mutations = []


def reject(code, check, *args):
    try:
        check(*args)
    except Rejected as exc:
        require(exc.args == (code,), "wrong rejection " + str(exc))
        mutations.append(code)
        return
    raise RuntimeError("surviving mutation " + code)


def dot(x, y):
    return sum((a*b for a, b in zip(x, y, strict=True)), F(0))


def add(x, y, t=1):
    return tuple(a + t*b for a, b in zip(x, y, strict=True))


def mv(g, x):
    return tuple(dot(row, x) for row in g)


def unit(n, i):
    return tuple(F(j == i) for j in range(n))


def gram(rows, w):
    n = len(rows[0])
    require(len(rows) == len(w) and all(len(r) == n for r in rows), "shape")
    return tuple(tuple(sum(F(a)*r[i]*r[j] for a, r in zip(w, rows, strict=True))
                       for j in range(n)) for i in range(n))


def solve(g):
    """Return either a nonzero null vector or the preimage of the ones vector."""
    n = len(g)
    a = [list(map(F, row)) + [F(1)] for row in g]
    piv = []
    for j in range(n):
        h = len(piv)
        k = next((r for r in range(h, n) if a[r][j]), None)
        if k is None:
            continue
        a[h], a[k] = a[k], a[h]
        a[h] = [v / a[h][j] for v in a[h]]
        for r in range(n):
            if r != h:
                a[r] = list(add(a[r], a[h], -a[r][j]))
        piv.append(j)
    if len(piv) == n:
        v = tuple(row[-1] for row in a)
        require(mv(g, v) == (1,)*n, "preimage")
        return ("regular" if sum(v) else "isotropic"), v
    j = next(k for k in range(n) if k not in piv)
    v = list(unit(n, j))
    for i, k in enumerate(piv):
        v[k] = -a[i][j]
    require(any(v) and not any(mv(g, v)), "kernel")
    return "singular", tuple(v)


def profile(g, c, x):
    n = len(x)
    z = add(x, (c,)*n)
    points = [add(z, unit(n, i), -1) for i in range(n)]
    return tuple(dot(u, mv(g, u)) for u in points)


def raw(rows, w, loss, c, x):
    z = add(x, (c,)*len(x))
    return tuple(sum(a*loss(dot(r, z)-r[i]) for a, r in zip(w, rows, strict=True))
                 for i in range(len(x)))


def quad_nodes(n):
    # Unisolvent for degree at most two, including constant and linear terms.
    yield (F(0),)*n
    for i in range(n):
        yield unit(n, i)
        yield tuple(-a for a in unit(n, i))
    for i, j in combinations(range(n), 2):
        yield add(unit(n, i), unit(n, j))


def reflect(v, x):
    return add(x, v, -2*F(sum(x))/sum(v))


def complete(g, c, transform):
    n = len(g)
    kind, v = solve(g)
    require(kind != "singular", "null line")
    require(kind != "isotropic", "isotropic line")
    require(n*c == 1, "centre")
    for x in quad_nodes(n):
        y = transform(x)
        require(y == reflect(v, x), "partner")
        require(transform(y) == x and profile(g, c, x) == profile(g, c, y), "reflection")


def balanced(rows, w):
    require(sum(w) == 1, "mass")
    tab = dict(zip(rows, w, strict=True))
    for s, mask in product(rows, repeat=2):
        r = tuple(a*b for a, b in zip(s, mask, strict=True))
        require(tab[s] == tab[r], "reversal")
    require(set(w) == {F(1, len(rows))}, "orbit")


def normal(loss):
    require(loss(1) + loss(-1) == 2, "unit")


def even_test(loss):
    normal(loss)
    for u in range(-12, 13):
        t = F(u, 5)
        require(loss(t) + loss(-t) == 2*t*t, "axis")


def binary():
    square = lambda t: t*t
    odd = lambda t: t*t + t**3
    twice = lambda t: 2*t*t
    even_test(odd)
    reject("axis", even_test, lambda t: t**4)
    reject("unit", normal, twice)
    for n in range(3, 7):
        rows = tuple(product((-1, 1), repeat=n))
        w = (F(1, 2**n),)*len(rows)
        balanced(rows, w)
        g = gram(rows, w)
        c = F(1, n)
        require(g == tuple(unit(n, j) for j in range(n)), "orthogonality")
        complete(g, c, lambda x: reflect((1,)*n, x))
        for x in quad_nodes(n):
            require(raw(rows, w, odd, c, x) == profile(g, c, x), "odd cancellation")
        zero = (F(0),)*n
        for wrong in (F(0), -c, c+c):
            y = (2*(c-wrong),)*n
            require(y != zero and profile(g, wrong, y) == profile(g, wrong, zero), "zero fibre")
        if n != 3:
            continue
        reject("mass", balanced, rows, tuple(2*b for b in w))
        bias = tuple(F(2+r[0]*r[1], 16) for r in rows)
        require(min(bias) > 0 and sum(bias) == 1, "support")
        reject("reversal", balanced, rows, bias)
        b = gram(rows, bias)
        require(b == ((1,F(1,2),0),(F(1,2),1,0),(0,0,1)), "biased Gram")
        v = (F(2,3), F(2,3), F(1))
        require(solve(b) == ("regular", v), "biased direction")
        complete(b, c, lambda x: reflect(v, x))
        reject("partner", complete, b, c, lambda x: reflect((1,)*n, x))
        reject("centre", complete, b, F(0), lambda x: reflect(v, x))
        g2 = tuple(tuple(2*u for u in row) for row in g)
        complete(g2, c, lambda x: reflect((1,)*n, x))
        for x in quad_nodes(n):
            require(raw(rows, bias, square, c, x) == profile(b, c, x), "drop reversal")
            require(raw(rows, w, twice, c, x) == profile(g2, c, x), "drop scale")
        require(profile(g, c, (1,1,1)) == profile(g, c, (-1,-1,-1)), "score fibre")
        require(profile(g, c, (-1,1,1)) != profile(g, c, (1,-1,-1)), "failed descent")


def census(d, live, left, right, keep=True):
    # Representatives of distinct realised sets, conditional on the native classification.
    if d == 1:
        size, sets = 1, (0, 1)
    else:
        size = 3
        sets = () if d == 0 or (d > 2 and not live) else ((1,) if d == 2 else (3, 5))
    full = 2**size - 1
    require(keep, "lost interior")
    return sum(left if v == 0 else right if v == full else keep for v in set(sets))


def vacuum():
    for d, live in product(range(6), (False, True)):
        counts = [census(d, live, a, b) for a, b in product((0, 1), repeat=2)]
        require(all(k == 1 for k in counts) == (d == 2), "stable")
        require(counts == ([0,1,1,2] if d == 1 else
                           [1]*4 if d == 2 else [2]*4 if d >= 3 and live else [0]*4), "filter")
    reject("lost interior", census, 2, True, 1, 1, False)


def vacuum_reading(h, a, ricci):
    metric = (-1, 1, 1, 1)
    require(all(ricci[i][j] == (-3*a)*metric[i]*(i == j)
                for i in range(4) for j in range(4)), "PDE")
    require(a == -h*h, "coefficient")


def bridge():
    flat = ((F(0),)*4,)*4
    vacuum_reading(0, 0, flat)
    reject("PDE", vacuum_reading, 0, F(-1,3), flat)
    for h in (F(2,3), F(-1), F(1)):
        ricci = tuple(tuple(3*h*h*s*(i == j) for j in range(4))
                      for i, s in enumerate((-1,1,1,1)))
        vacuum_reading(h, -h*h, ricci)
        reject("coefficient", vacuum_reading, 0, -h*h, ricci)


def weighted():
    counts = Counter()
    # Three ternary axis probes, each weight chosen independently. Include an
    # exceptional full-rank form with G^{-1}1 of zero sum.
    axes = tuple(unit(3, j) for j in range(3))
    rows = axes + ((1, -1, 1),)
    cases = [(rows, w) for w in product((F(-1,2), F(0), F(1)), repeat=4)]
    for k in range(3, 7):
        alphabet = tuple(F(i-1) for i in range(k))
        probe = tuple(product(alphabet, repeat=3))
        cases.append((probe, tuple(F(i+1, len(probe)*(len(probe)+1)//2)
                                   for i in range(len(probe)))))
    for a, w in cases:
        g = gram(a, w)
        kind, v = solve(g)
        counts[kind] += 1
        c = F(1,3)
        for x in quad_nodes(3):
            require(profile(g, c, x) == raw(a, w, lambda t: t*t, c, x), "weighted cost")
        if kind == "regular":
            complete(g, c, lambda x: reflect(v, x))
        for shift in (c, F(0), F(-1,7)):
            if kind != "regular":
                z = (1-3*shift, 0, 0)
                line = {add(z, v, t) for t in range(-2, 3)}
                require(len(line) == 5 and len({profile(g, shift, y) for y in line}) == 1,
                        "infinite fibre")
            else:
                for x in quad_nodes(3):
                    y = add(x, v, -2*(sum(x)+3*shift-1)/sum(v))
                    require(profile(g, shift, x) == profile(g, shift, y), "affine")
                    if not any(x):
                        require((x == y) == (shift == c), "linearity")
        # Direct collision equation for arbitrary pairs. Force both truth values.
        points = tuple(product((-1, 1), repeat=3)) + ((0,0,0),)
        vals = {x: profile(g, c, x) for x in points}
        for x, y in product(points, repeat=2):
            u = mv(g, add(y, x, -1))
            pair = len(set(u)) == 1 and u[0]*(sum(y)+sum(x)) == 0
            require((vals[x] == vals[y]) == pair, "secant")
    require(set(counts) == {"regular", "singular", "isotropic"}, "coverage")
    reject("null line", complete, gram(axes, (1,1,0)), c, lambda x: x)
    reject("isotropic line", complete, gram(axes, (1,1,F(-1,2))), c, lambda x: x)
    return counts


def horizon():
    states = tuple(product((0, 1), repeat=4))
    for rotate in (False, True):
        def step(z):
            a, b, c, d = z
            return (b,c,a,d) if rotate else z

        def window(x, r):
            record = ()
            for _ in range(r):
                record += (x[0],)
                x = step(x)
            return record

        require({step(x) for x in states} == set(states), "stationarity")
        sizes, errors = [], []
        for r in range(1, 5):
            classes = {}
            for x in states:
                classes.setdefault(window(x,r), []).append(x)
            sizes.append(len(classes))
            loss = F(0)
            for group in classes.values():
                count = Counter(window(step(x), r) for x in group)
                loss += F(len(group),16)*(1-sum(F(v,len(group))**2 for v in count.values()))
            errors.append(loss)
        require(sizes == ([2,4,8,8] if rotate else [2]*4), "horizon")
        require(errors == ([F(1,2),F(1,2),0,0] if rotate else [0]*4), "impurity")


def charges():
    even = [x for x in product((0,1), repeat=5) if sum(x)%2 == 0]
    y = [dot(x, (-2,-2,-2,3,3)) for x in even]
    q = [dot(x, (-1,-1,-1,3,0)) for x in even]
    t = add(tuple(2*u for u in q), y, -1)
    require(len(even) == 16 and [dot(t,t),dot(y,y),dot(q,q),dot(t,y)] == [72,120,48,0],
            "trace")
    require(dot(t,t)/36/(dot(q,q)/9) == F(3,8), "ratio")
    holes = [x for x in product((0,1), repeat=3) if (2*sum(x)-3)%3 == 2]
    require(len(holes)*len(even) == 48, "packets")


PIN = "ad7046d2c4797d84107ffd4ae75a2ae2f5a82fca0a8764d010f3553592911845"


def hygiene(source):
    require(source.startswith("import Mathlib\n") and source.count("import ") == 1, "import")
    banned = r"\b(sorry|admit|axiom|unsafe|partial|native_decide|sorryAx|set_option|run_cmd|extern|opaque)\b"
    require(re.search(banned, source) is None and "#" not in source, "forbidden")
    for name in ("gram_form", "gram_symm", "secant", "collision", "necessary",
                 "complete_reflection", "weighted_iff"):
        require(source.count("theorem " + name + " ") == 1, "declaration")
    for token in ("Function.Injective M", "total v ≠ 0", "c = 1 / ((d + 3 : ℕ) : ℝ)",
                  "∃ T, Complete M c T", "code (rows r j)", "end InferenceScoreRigidity"):
        require(token in source, "statement")
    require(sha256(source.encode()).hexdigest() == PIN, "source pin")


def lean():
    source = Path(__file__).with_name("InferenceScoreRigidityGeneralization.lean").read_bytes().decode()
    hygiene(source)
    for s in ("sorry", "admit", "axiom", "unsafe", "native_decide", "set_option", "run_cmd"):
        reject("forbidden", hygiene, source+"\n"+s+"\n")
    for old, new, code in (("import Mathlib", "import Std", "import"),
                           ("theorem collision", "theorem changed", "declaration"),
                           ("total v ≠ 0", "total v = 0", "statement"),
                           ("c = 1 /", "c = 2 /", "statement"),
                           ("-2 * total x", "-3 * total x", "source pin")):
        reject(code, hygiene, source.replace(old, new))


def main():
    binary()
    vacuum()
    bridge()
    tally = weighted()
    horizon()
    charges()
    lean()
    print("PASS binary widths 3..6 | masks, even loss, Gram, complete partner")
    print("PASS endpoint census | d=2 stable | d=1 asymmetric escape | four drops")
    print("PASS weighted designs", " ".join(f"{k}={tally[k]}" for k in sorted(tally)))
    print("PASS charge traces, failed descent, observation horizons 1 and 3")
    print("PASS Lean static checks | uncompiled_source | mutations rejected", len(mutations))


if __name__ == "__main__":
    main()
