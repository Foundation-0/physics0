"""Exact trace distance and Umegaki relative entropy comparisons for small blocks."""

from fractions import Fraction as F
from math import isqrt, lcm, prod

if __name__ == "__main__":
    from pathlib import Path
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from qcert.channels import apply, completeness, operators
from qcert.exact import (
    I, add, adj, density, eye, matrix, mul, rational, require, scale, tabulate, trace, unit,
)


def _root(f):
    r = F(isqrt(f.numerator), isqrt(f.denominator))
    require(r*r == f, "irrational spectral gap")
    return r


def spectral(a):
    """Resolve a positive definite qubit block and optional scalar tail."""
    n = len(a)
    require(n in (2, 3) and a == adj(a), "expected Hermitian small block")
    b = tuple(row[:2] for row in a[:2])
    gap = _root((b[0][0] - b[1][1]).real()**2 + 4*b[0][1].norm2())
    center = trace(b).real() / 2
    if gap:
        hi, lo = center + gap/2, center - gap/2
        p = scale(1/gap, add(b, scale(-lo, eye(2))))
        pairs = [(hi, p), (lo, add(eye(2), scale(-1, p)))]
    else:
        pairs = [(center, eye(2))]
    if n == 3:
        pairs = [(w, tabulate(3, 3, lambda i, j: p[i][j] if i < 2 and j < 2 else 0))
                 for w, p in pairs] + [(a[2][2].real(), unit(3, 2, 2))]
    for w, p in pairs:
        require(w > 0, "relative entropy fixture must be full rank")
        require(p == adj(p) and mul(p, p) == p, "spectral projector")
        require(mul(a, p) == scale(w, p), "spectral residual")
    require(add(*(p for _, p in pairs)) == eye(n), "incomplete spectrum")
    return pairs


def _entropy_terms(rho, sigma):
    """D(rho||sigma) = sum c log(r). Preserve each rational c and r."""
    left, right = spectral(rho), spectral(sigma)
    return tuple((p * trace(mul(u, v)).real(), p/q)
                 for p, u in left for q, v in right)


def compare_logs(terms):
    """Certify sum c log(r) >= 0 by clearing denominators and exponentiating."""
    terms = tuple((rational(c), rational(r)) for c, r in terms)
    require(all(r > 0 for _, r in terms), "log domain")
    common = lcm(*(c.denominator for c, _ in terms))
    exponents = [int(c * common) for c, _ in terms]
    # Bound the size of temporary products for out-of-scope inputs.
    bits = sum(abs(e) * max(r.numerator.bit_length(), r.denominator.bit_length())
               for e, (_, r) in zip(exponents, terms, strict=True))
    require(bits <= 2_000_000, "log comparison too large")
    ratio = prod((r**e for e, (_, r) in zip(exponents, terms, strict=True)), start=F(1))
    require(ratio >= 1, "relative entropy increased")
    return {"multiplier": common, "strict": ratio > 1}


def trace_distance2(rho, sigma):
    """For traceless Hermitian delta supported on a qubit, D² = Tr(delta²)/2."""
    delta = add(rho, scale(-1, sigma))
    require(not trace(delta) and delta == adj(delta), "not a state difference")
    require(all(not x for i, row in enumerate(delta) for j, x in enumerate(row)
                if i >= 2 or j >= 2), "difference exceeds qubit block")
    return trace(mul(delta, delta)).real() / 2


def processing(ks):
    ks = operators(ks)
    require(len(ks[0]) in (2, 3), "expected qubit or qutrit channel")
    require(completeness(ks) == eye(len(ks[0])), "channel must be TP")
    rho = matrix([[F(1, 2), -3*I/10], [3*I/10, F(1, 2)]])
    sigma = matrix([[F(3, 4), 0], [0, F(1, 4)]])
    if len(ks[0]) == 3:
        def extend(a):
            return tabulate(3, 3, lambda i, j: 2*a[i][j]/3 if i < 2 and j < 2
                            else (F(1, 3) if i == j else 0))
        rho, sigma = extend(rho), extend(sigma)
    out_rho, out_sigma = apply(ks, rho), apply(ks, sigma)
    for state in (rho, sigma, out_rho, out_sigma):
        density(state)
    require(mul(rho, sigma) != mul(sigma, rho), "expected noncommuting inputs")
    before, after = trace_distance2(rho, sigma), trace_distance2(out_rho, out_sigma)
    require(before >= after >= 0, "trace distance increased")
    in_terms = _entropy_terms(rho, sigma)
    out_terms = _entropy_terms(out_rho, out_sigma)
    comparison = compare_logs(in_terms + tuple((-c, r) for c, r in out_terms))
    return {"inputs": (rho, sigma), "outputs": (out_rho, out_sigma),
            "trace_distance_squared": (before, after),
            "entropy_in": in_terms, "entropy_out": out_terms, "entropy_gap": comparison}
