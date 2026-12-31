"""Recompute order defects of published, rounded splittings using exact rationals.

Sources for the decimal inputs:
  Yoshida, Phys. Lett. A 150 (1990), Table 1 solution A.
  Blanes & Moan, JCAM 142 (2002), p.318 Tables 2 and 3.
  Omelyan, Mryglod & Folk, Comput. Phys. Commun. 146 (2002),
  preprint cond-mat/0110585 eq (20).
The decimal strings are from the papers, independently of any C file.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import factorial


def palindrome(s, n):
    """Fill each missing middle entry or pair by consistency."""
    left = list(map(Q, s.split()))
    gap = n - 2*len(left)
    if gap not in (1, 2):
        raise ValueError("incomplete palindrome")
    return left + [(1 - 2*sum(left)) / gap]*gap + left[::-1]


def yoshida(z):
    w = z + [1-2*sum(z)] + z[::-1]
    return [(l+r)/2 for l, r in zip([Q()]+w, w+[Q()])], w


def schemes():
    yield "Y6A", 6, "AB", *yoshida(list(map(Q, ".784513610477560 .235573213359357 -1.17767998417887".split())))
    xi, lam, chi = map(Q, ".1786178958448091 -.2123418310626054 -.06626458266981849".split())
    yield "PEFRL", 4, "AB", [xi, chi, 1-2*(xi+chi), chi, xi], [Q(1,2)-lam, lam, lam, Q(1,2)-lam]
    yield "PRK6", 4, "AB", palindrome(
        ".0792036964311957 .353172906049774 -.0420650803577195", 7), palindrome(
        ".209515106613362 -.143851773179818", 6)
    yield "PRK10", 6, "AB", palindrome(
        ".0502627644003922 .413514300428344 .0450798897943977 -.188054853819569 .541960678450780", 11), palindrome(
        ".148816447901042 -.132385865767784 .067307604692185 .432666402578175", 10)
    yield "SRKN6b", 4, "BA", palindrome(
        ".0829844064174052 .396309801498368 -.0390563049223486", 7), palindrome(
        ".245298957184271 .604872665711080", 6)
    yield "SRKN11b", 6, "BA", palindrome(
        ".0414649985182624 .198128671918067 -.0400061921041533 .0752539843015807 -.0115113874206879", 12), palindrome(
        ".123229775946271 .290553797799558 -.127049212625417 -.246331761062075 .357208872795928", 11)


@cache
def reduce_rkn(w):
    """ABBB -> 3 BABB - 3 BBAB + BBBA. Lex increases, no self-overlap."""
    if "ABBB" not in w:
        return {w: 1}
    left, right = w.split("ABBB", 1)
    normal = defaultdict(int)
    for replacement, coeff in (("BABB", 3), ("BBAB", -3), ("BBBA", 1)):
        for s, c in reduce_rkn(left + replacement + right).items():
            normal[s] += coeff*c
    return dict(normal)


def errors(ab, x, y, degree):
    if len(x) != len(y) + 1 or any(a != a[::-1] or sum(a) != 1 for a in (x, y)):
        raise ValueError("inconsistent coefficients")
    poly = {"": Q(1)}
    for j in range(len(x) + len(y)):
        letter = ab[j % 2]
        c = (x, y)[j % 2][j//2]
        terms = [c**k / factorial(k) for k in range(degree+1)]
        result = defaultdict(Q)
        for w, v in poly.items():
            for k in range(degree + 1 - len(w)):
                result[w + letter*k] += terms[k]*v
        poly = result
    for n in range(1, degree+1):
        free, reduced = {}, defaultdict(Q)
        for t in product("AB", repeat=n):
            w = "".join(t)
            e = poly.get(w, Q()) - Q(1, factorial(n))
            free[w] = e
            for s, c in reduce_rkn(w).items():
                reduced[s] += c*e
        yield max(map(abs, free.values())), max(map(abs, reduced.values()))


def main():
    print("method  nominal_p   max_free_1:p   max_RKN_1:p    max_free_p+1    max_RKN_p+1")
    for name, p, ab, x, y in schemes():
        free, rkn = zip(*errors(ab, x, y, p+1))
        levels = max(free[:p]), max(rkn[:p]), free[p], rkn[p]
        print(f"{name:9} {p}   " + " ".join(f"{float(r):14.6e}" for r in levels))
        # Test both that rounding is visible, and that a mistaken order is rejected.
        if not (0 < levels[1] < Q(1,10**14) and levels[3] > Q(1,10**10)):
            raise ArithmeticError("published RKN defect out of range for "+name)
        if name == "SRKN11b":
            if not (max(free[:4]) < Q(1,10**14) and free[4] > Q(1,10**10)):
                raise ArithmeticError("generic fifth-degree defect missing")
        elif not 0 < levels[0] < Q(1,10**14):
            raise ArithmeticError("free defect out of range for "+name)
    print("PASS (exact tests on rounded decimals, displayed defects rounded for readability)")



# For every table choose a square subsystem of order equations and certify
# existence of a nearby isolated real zero with exact rational arithmetic.
def coordinates(name, x, y):
    if name == "Y6A":
        return y[:3], yoshida

    def half(a):
        return (len(a)-1)//2

    def complete(left, size):
        center = size-2*len(left)
        return left + [(1-2*sum(left))/center]*center + left[::-1]

    def expand(z):
        return complete(z[:half(x)], len(x)), complete(z[half(x):], len(y))

    return x[:half(x)]+y[:half(y)], expand


def prefixes(stages, n):
    poly = {"": Q(1)}
    for letter, c in stages:
        yield poly
        nxt = defaultdict(Q)
        power = [c**k / factorial(k) for k in range(n+1)]
        for w, r in poly.items():
            for k in range(n+1-len(w)):
                nxt[w+letter*k] += r*power[k]
        poly = nxt
    yield poly


def maxnorm(x):
    return max(map(abs, x))


def gauss(jac):
    """Invert a maximal-rank column submatrix, choosing columns by pivoting."""
    n = len(jac)
    a = [row[:] + [Q(i == j) for j in range(n)] for i, row in enumerate(jac)]
    columns = []
    for i in range(n):
        _, j, k = max((abs(a[j][k]), j, k) for j in range(i,n)
                      for k in range(len(jac[0])) if k not in columns)
        if not a[j][k]:
            raise ArithmeticError("rank deficient")
        columns.append(k)
        a[i], a[j] = a[j], a[i]
        a[i] = [u/a[i][k] for u in a[i]]
        for j in range(n):
            if j != i:
                a[j] = [u-a[j][k]*v for u, v in zip(a[j], a[i])]
    inverse = [row[-n:] for row in a]
    if any(sum(jac[i][k]*inverse[r][j] for r,k in enumerate(columns)) != (i==j)
           for i in range(n) for j in range(n)):
        raise ArithmeticError("failed inverse check")
    return columns, inverse


def system(name, p, ab, x, y):
    z, expand = coordinates(name, x, y)
    selected = ["AAB", "ABB"]
    if p == 6:
        selected += ["AAAAB", "AAABB", "AABAB", "AABBB", "ABABB", "ABBBB"]
    if name == "SRKN11b":
        selected = [w for w in selected if "ABBB" not in w]
    if name == "Y6A":
        selected = ["AAB", "AAAAB", "AABAB"]
    d = p-1

    def stages(v):
        a, b = expand(v)
        return [u for pair in zip(a, b) for u in pair]+[a[-1]]

    # Derivatives of all stage lengths. The dependence on z is affine.
    constant = stages([Q()]*len(z))
    columns = [[u-v for u,v in zip(stages([Q(i==j) for j in range(len(z))]), constant)]
               for i in range(len(z))]
    sensitivity = max(sum(map(abs,col)) for col in columns)

    def equations(v):
        lengths = stages(v)
        seq = list(zip(ab*len(lengths), lengths))
        pre = list(prefixes(seq, d))
        rev = list(prefixes(seq[::-1], d))[::-1]
        vals = [Q()]*len(selected)
        jac = [[Q()]*len(z) for _ in selected]
        for n in range(3, d+1, 2):
            for word in product("AB", repeat=n):
                w = "".join(word)
                normal = reduce_rkn(w) if name == "SRKN11b" else {w: 1}
                rows = [(i,normal[s]) for i,s in enumerate(selected) if normal.get(s,0)]
                if not rows:
                    continue
                # d exp(tX)/dt = X exp(tX). Insert X at every allowed cut.
                row = []
                for k, (letter, _) in enumerate(seq):
                    row.append(sum(pre[k].get(w[:j], 0)*rev[k].get(w[j+1:][::-1], 0)
                                   for j in range(n) if w[j]==letter))
                for i, factor in rows:
                    vals[i] += factor*(pre[-1].get(w,0)-Q(1, factorial(n)))
                    for j, col in enumerate(columns):
                        jac[i][j] += factor*sum(u*r for u, r in zip(row, col) if r)
        return vals, jac

    return z, expand, equations, sensitivity


def certify(name, p, ab, x, y):
    z, expand, equations, sensitivity = system(name, p, ab, x, y)
    original = z[:]
    free = None
    scale, radius = 10**90, Q(1, 10**74)
    for _ in range(7):
        f, jac = equations(z)
        if free is None:
            free, _ = gauss(jac)
        order, inverse = gauss([[row[k] for k in free] for row in jac])
        inc = [sum(r*u for r,u in zip(row,f)) for row in inverse]
        if maxnorm(inc) < radius/4:
            break
        for j, correction in zip(order, inc):
            k = free[j]
            z[k] = Q(round((z[k]-correction)*scale), scale)
    else:
        raise ArithmeticError("Newton refinement failed for "+name)

    # Sup-norm ball around z, free coordinates only. Bounds on first and second
    # derivatives follow by differentiating exp(C*t) coefficientwise, where
    # C bounds sum_i |stage_i|. Reduction may amplify a word by factor R.
    n = len(f)
    xx, yy = expand(z)
    C = sum(map(abs, xx+yy))+n*sensitivity*radius
    R = max(sum(map(abs,reduce_rkn("".join(w)).values()))
            for d in range(p+2) for w in product("AB",repeat=d))
    lip = R*n*n*sensitivity**2*max(C**j / factorial(j) for j in range(p-2))
    slope = R*n*sensitivity*max(C**j / factorial(j) for j in range(p+1))
    contraction = lip*radius*max(sum(map(abs,row)) for row in inverse)
    defects = [r[name=="SRKN11b"] for r in errors(ab, xx, yy, p+1)]
    gap = maxnorm([a-b for a,b in zip(z,original)])
    if not (contraction < Q(1,2) and maxnorm(defects[:-1])+slope*radius < Q(1,10**60)
            and defects[-1]-slope*radius > Q(1,10**10) and gap < Q(1,10**10)):
        raise ArithmeticError("root box failed for "+name)
    numbers = [q*scale for q in z]
    if any(q.denominator != 1 for q in numbers):
        raise ArithmeticError("center representation failed")
    print(name, "free", sorted(free), "max center change %.4e" % float(gap),
          "contraction <= %.5e" % (2*float(contraction)),
          "word error <= %.5e" % (2*float(maxnorm(defects[:-1])+slope*radius)))
    for j, q in enumerate(numbers):
        print(f"  z[{j}] = {q} / 10^90")


if __name__ == "__main__":
    main()
    print("Rational centers. Free coordinates have radius 1/10^74. Other coordinates are exact.")
    for arguments in schemes():
        certify(*arguments)
    print("PASS (contraction and interval enclosures on nearby algebraic solutions)")
