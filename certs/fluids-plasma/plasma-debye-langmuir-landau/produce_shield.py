"""Generate rational point-source certificates by elimination on a ring."""

from fractions import Fraction


def _factor(n, h, kappa2):
    # Assemble each edge once. Parallel edges and self-loops need no special case.
    a = [[Fraction(0)] * n for _ in range(n)]
    weight = 1 / h**2
    for i in range(n):
        j = (i + 1) % n
        a[i][i] += kappa2 + weight
        a[j][j] += weight
        a[i][j] -= weight
        a[j][i] -= weight

    # Successive Schur complements. Keep the multipliers below the diagonal.
    for k in range(n):
        for i in range(k + 1, n):
            a[i][k] /= a[k][k]
            for j in range(k + 1, i + 1):
                a[i][j] -= a[i][k] * a[k][k] * a[j][k]
    return a


def _solve(factors, point):
    n = len(factors)
    values = [point] + [Fraction(0)] * (n - 1)
    for i in range(n):
        values[i] -= sum(factors[i][j] * values[j] for j in range(i))
    for i in reversed(range(n)):
        values[i] /= factors[i][i]
        values[i] -= sum(factors[j][i] * values[j] for j in range(i + 1, n))
    return values


def _certificate(n, h, eps, q, n0, charge, r):
    # alpha = 1 gives the nonsquare characteristic discriminant 5.
    alpha = Fraction(1) if r is None else (1 - r)**2 / r
    kappa2 = alpha / h**2
    thermal = n0 * q**2 / (eps * kappa2)
    factors = _factor(n, h, kappa2)
    phi = _solve(factors, charge / (eps * h))
    induced = [-eps * kappa2 * x for x in phi]
    row = {
        "period": n,
        "h": str(h),
        "eps": str(eps),
        "q": str(q),
        "n0": str(n0),
        "kBT": str(thermal),
        "Q": str(charge),
        "kappa2": str(kappa2),
        "lower": [str(x) for i, a in enumerate(factors) for x in a[:i]],
        "pivots": [str(a[i]) for i, a in enumerate(factors)],
        "phi": list(map(str, phi)),
        "rho_ind": list(map(str, induced)),
        "periodic_charge": str(h * sum(induced)),
        "coulomb_projection": str(charge / eps),
    }
    if r is not None:
        phi0 = charge * h / (eps * (1 / r - r))
        rho0 = -eps * kappa2 * phi0
        row.update(
            r=str(r),
            line_phi0=str(phi0),
            line_rho0=str(rho0),
            line_tail_charge=str(h * rho0 * r / (1 - r)),
            line_charge=str(h * rho0 * (1 + r) / (1 - r)),
        )
    return row


def rows():
    """Cross periods and charge signs with six split and one nonsplit case."""
    roots = [Fraction(a, b) for a, b in
             ((1, 32), (1, 3), (1, 2), (2, 3), (9, 10), (63, 64))]
    for n in (1, 2, 3, 4, 5, 7, 8, 12, 17):
        for i, r in enumerate(roots + [None]):
            h = Fraction(n + 1, i + 2)
            eps = Fraction(i + 3, n + 2)
            q = Fraction(n + i + 1, 3)
            n0 = Fraction(n + 4, i + 5)
            for sign in (-1, 1):
                charge = sign * Fraction(n + 2, i + 1)
                yield _certificate(n, h, eps, q, n0, charge, r)
