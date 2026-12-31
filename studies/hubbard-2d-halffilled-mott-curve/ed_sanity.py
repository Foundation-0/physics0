#!/usr/bin/env python3
"""Exact convention check on the periodic 2x2 torus (each bond counted twice, as on every L x L torus with 2 bonds per site)
and on the open 2x2 plaquette.  Integers and Fractions only."""
import itertools
import sys
from fractions import Fraction as F


def states(n, k):
    return [sum(1 << i for i in t) for t in itertools.combinations(range(n), k)]


def ham(n, bonds, nu, nd, U, ph):
    """integer matrix 4*H; H = -sum_b a_b (c+c + h.c.) + U sum n n   (ph: U sum (n-1/2)(n-1/2))"""
    A, B = states(n, nu), states(n, nd)
    basis = [(a, b) for a in A for b in B]
    pos = {s: i for i, s in enumerate(basis)}
    M = [[0] * len(basis) for _ in basis]
    for (a, b), i in pos.items():
        for s in range(n):
            u, d = a >> s & 1, b >> s & 1
            M[i][i] += U * (2 * u - 1) * (2 * d - 1) if ph else 4 * U * u * d
        for (p, q), w in bonds.items():
            for x, y in ((p, q), (q, p)):          # c+_x c_y
                for sp, m in ((0, a), (1, b)):
                    if m >> y & 1 and not m >> x & 1:
                        lo, hi = min(x, y), max(x, y)
                        s = bin(m >> lo + 1 & (1 << hi - lo - 1) - 1).count('1')
                        k = m ^ 1 << x ^ 1 << y
                        M[pos[(k, b) if sp == 0 else (a, k)]][i] += -4 * w * (-1) ** s
    return M


def below(M, x):
    """number of eigenvalues of M below x, exact LDL^T"""
    n = len(M)
    M = [[F(v) for v in r] for r in M]
    for i in range(n):
        M[i][i] -= x
    neg = 0
    for k in range(n):
        p = M[k][k]
        if p == 0:
            raise RuntimeError('zero pivot')
        neg += p < 0
        for i in range(k + 1, n):
            f = M[i][k] / p
            if f:
                for j in range(k, n):
                    M[i][j] -= f * M[k][j]
    return neg


def ground(M, steps=44):
    lo, hi = F(-1000), F(1001, 7)
    for _ in range(steps):
        mid = (lo + hi) / 2 + F(1, 10 ** 9 + 7)
        if below(M, mid):
            hi = mid
        else:
            lo = mid
    return lo / 4, hi / 4


def dec(q, d=12):
    s = '-' if q < 0 else ''
    q = abs(q)
    n = q.numerator * 10 ** d // q.denominator
    return '%s%d.%0*d' % (s, n // 10 ** d, d, n % 10 ** d)


def main():
    P = {(0, 1): 1, (2, 3): 1, (0, 2): 1, (1, 3): 1}
    T = {b: 2 for b in P}
    chain = {(0, 1): 1}
    print('h_std - h_PH = (U/4) N on N sites at half filling, as an exact integer matrix identity; energies per site from exact LDL^T bisection')
    for U in (2, 4, 6, 8, 12):
        for name, k, bonds, n1 in (('open dimer', 2, chain, 1), ('open 2x2 (4 bonds)', 4, P, 2), ('periodic 2x2 (8 bonds)', 4, T, 2)):
            S, H = ham(k, bonds, n1, n1, U, False), ham(k, bonds, n1, n1, U, True)
            n = len(S)
            # ham returns 4 H, so 4 (h_std - h_PH) must be the scalar 4 (U/4) k = U k
            if any(S[i][j] - H[i][j] != (U * k if i == j else 0) for i in range(n) for j in range(n)):
                raise RuntimeError('shift')
            a, b = ground(S)
            c, d = ground(H)
            if not (c / k + F(U, 4) < b / k and a / k < d / k + F(U, 4)):
                raise RuntimeError('ground-state brackets are inconsistent with the shift')
            print('U = %2d  %-23s E_std/N in (%s, %s)  E_PH/N in (%s, %s)  shift %s' % (U, name, dec(a / k), dec(b / k), dec(c / k), dec(d / k), F(U, 4)))
            if k == 2:      # closed form (U - sqrt(U^2 + 16)) / 2 of the dimer, checked by squaring
                f = lambda e: e * e - U * e - 4
                if not (f(a) > 0 > f(b)):
                    raise RuntimeError('dimer')
        ph0 = ground(ham(4, T, 2, 2, U, True))
        for nu in range(5):
            for nd in range(nu + 1):
                if (nu, nd) != (2, 2) and below(ham(4, T, nu, nd, U, True), 4 * ph0[0]):
                    raise RuntimeError('sector below half filling')
    print('h_PH on the periodic 2x2 cluster: for every U no sector (N_up, N_dn) lies below the half-filled one')
    print('PASS')


main()
sys.exit(0)
