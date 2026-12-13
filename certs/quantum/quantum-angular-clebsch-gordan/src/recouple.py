"""Wigner 6j certificates. Arguments are doubled, rows are (a,b,c), (d,e,f).

The factorial and pentagon conventions follow DLMF 34.4.2 and 34.5.16.
The overlap uses four lowering-oracle CG coefficients per magnetic triple.
"""

from fractions import Fraction
from functools import cache
from itertools import product
from math import factorial, isqrt, prod

from lowering import cg


def _channels(a, b):
    return range(abs(a - b), a + b + 1, 2)


def _phase(doubled):
    if doubled % 2:
        raise ValueError("nonintegral phase exponent")
    return (-1) ** (doubled // 2)


@cache
def sixj(a, b, c, d, e, f):
    """Racah factorial formula as a signed square."""
    faces = ((a, b, c), (a, e, f), (d, b, f), (d, e, c))
    if any(w not in _channels(u, v) for u, v, w in faces):
        return 0, Fraction(0)
    low = [sum(face) // 2 for face in faces]
    high = [(a+b+d+e) // 2, (a+c+d+f) // 2, (b+c+e+f) // 2]
    prefactor = prod(
        Fraction(prod(factorial(t - j) for j in face), factorial(t + 1))
        for t, face in zip(low, faces)
    )
    total = Fraction(0)
    for z in range(max(low), min(high) + 1):
        denominator = prod(factorial(z - t) for t in low)
        denominator *= prod(factorial(t - z) for t in high)
        total += Fraction((-1) ** z * factorial(z + 1), denominator)
    return (total > 0) - (total < 0), prefactor * total**2


def _multiply(*factors):
    sign, square = 1, Fraction(1)
    for s, q in factors:
        sign *= s
        square *= q
    return sign, square


def _common(terms):
    """Write each signed radical as a rational times the same positive root."""
    base = next((q for _, q in terms if q), Fraction(1))
    coeffs = []
    for sign, square in terms:
        if sign not in (-1, 0, 1) or (sign == 0) != (square == 0) or square < 0:
            raise ValueError("invalid signed square")
        ratio = square / base
        n, d = ratio.numerator, ratio.denominator
        root = isqrt(n * d)
        if root * root != n * d:
            raise ValueError("incompatible square classes")
        coeffs.append(Fraction(sign * root, d))
    return base, coeffs


def _add(terms):
    base, coeffs = _common(terms)
    total = sum(coeffs)
    return (total > 0) - (total < 0), base * total**2


@cache
def overlap(a, b, c, d, e, f):
    """Project ((a b)c d)e onto (a (b d)f)e at maximum total weight."""
    terms = []
    for m in range(-a, a + 1, 2):
        for n in range(-b, b + 1, 2):
            p = e - m - n
            if abs(p) > d or abs(m + n) > c or abs(n + p) > f:
                continue
            terms.append(_multiply(
                cg(a, m, b, n, c, m + n), cg(c, m + n, d, p, e, e),
                cg(b, n, d, p, f, n + p), cg(a, m, f, n + p, e, e),
            ))
    return _add(terms)


def _check_contraction(spins, value):
    a, b, c, d, e, f = spins
    s, q = value
    direct = overlap(*spins)
    if direct != (_phase(a+b+d+e) * s, (c + 1) * (f + 1) * q):
        raise ValueError(f"6j contraction failed at {spins}")
    return direct


def orthogonal(rows, labels, summed, dot):
    """Check DLMF 34.5.14 and export its symmetrically normalized form."""
    normalized = [
        [(s, q * (j + 1) * (k + 1)) for (s, q), k in zip(row, summed)]
        for row, j in zip(rows, labels)
    ]
    for i, j in product(range(len(rows)), repeat=2):
        target = int(i == j)
        terms = [
            (s * t, q * r * ((labels[i] + 1) * (k + 1))**2)
            for (s, q), (t, r), k in zip(rows[i], rows[j], summed)
        ]
        if _add(terms) != (target, target):
            raise ValueError(f"6j orthogonality failed for {labels[i]}, {labels[j]}")
        dot(3, normalized[i], normalized[j], target)


def _pentagon_terms(spins, symbol):
    a, b, c, d, e, f, g, h, i = spins
    sign, square = _multiply(symbol(a, b, c, d, e, f), symbol(g, h, c, d, e, i))
    terms = [(_phase(a+b+c+g+h+d+e) * sign, square)]
    xs = [x for x in _channels(a, g) if x in _channels(h, b) and x in _channels(f, i)]
    for x in xs:
        s, q = _multiply(
            symbol(a, g, x, h, b, c),
            symbol(f, i, x, g, a, e),
            symbol(f, i, x, h, b, d),
        )
        terms.append((_phase(f+i+x) * s, (x + 1)**2 * q))
    return xs, terms


def _check_pentagon(spins, xs, terms):
    base, (lhs, *rhs) = _common(terms)
    if not xs or len(xs) != len(rhs) or lhs - sum(rhs) != 0:
        raise ValueError(f"pentagon failed at {spins}")
    return {"spins": spins, "x": xs, "scale2": base, "lhs": lhs, "rhs": rhs}


def pentagon(spins, symbol=sixj):
    """Return the signed two-symbol and three-symbol sides in common units."""
    xs, terms = _pentagon_terms(spins, symbol)
    return _check_pentagon(spins, xs, terms)


def _pentagon_grid():
    # Glue two admissible tetrahedra on the shared face (d,e,c).
    grid = range(5)
    for d, e in product(grid, repeat=2):
        for c in _channels(d, e):
            if c not in grid:
                continue
            caps = [
                (a, b, f) for a, b in product(grid, repeat=2)
                if c in _channels(a, b)
                for f in _channels(a, e) if f in grid and f in _channels(b, d)
            ]
            for (a, b, f), (g, h, i) in product(caps, repeat=2):
                yield a, b, c, d, e, f, g, h, i


def certify(record, dot, symbol=sixj):
    """Enumerate every total and both intermediate channels for 0 <= a,b,d <= 6."""
    blocks = entries = zeros = 0
    for a, b, d in product(range(7), repeat=3):
        for e in range((a+b+d) % 2, a+b+d + 1, 2):
            cs = [c for c in _channels(a, b) if c in _channels(d, e)]
            fs = [f for f in _channels(b, d) if f in _channels(a, e)]
            if len(cs) != len(fs):
                raise ValueError("recoupling dimensions disagree")
            if not cs:
                continue
            blocks += 1
            rows = []
            for c in cs:
                row = []
                for f in fs:
                    spins = a, b, c, d, e, f
                    s, q = symbol(*spins)
                    direct = _check_contraction(spins, (s, q))
                    record("sixj", {"spins": spins, "value": (s, q), "overlap": direct})
                    row.append((s, q))
                    entries += 1
                    zeros += int(s == 0)
                rows.append(row)
            orthogonal(rows, cs, fs, dot)
            orthogonal(list(zip(*rows)), fs, cs, dot)

    count = multi = terms = 0
    for spins in _pentagon_grid():
        certificate = pentagon(spins, symbol)
        record("pentagon", certificate)
        count += 1
        terms += len(certificate["x"])
        multi += int(sum(bool(q) for q in certificate["rhs"]) >= 2)
    return {
        "sixj_blocks": blocks, "sixj": entries, "sixj_zeros": zeros,
        "sixj_dots": 2 * entries, "pentagons": count,
        "pentagon_terms": terms, "pentagon_multiterm": multi,
    }
