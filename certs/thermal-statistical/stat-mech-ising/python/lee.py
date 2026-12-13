"""Finite Lee–Yang certificates by spin sums and rational Sturm division."""

from fractions import Fraction
from itertools import combinations, product
from math import comb

from exact import require


def graphs():
    for n in (2, 3, 4):
        yield f"K{n}", n, list(combinations(range(n), 2))
    for n in (4, 5, 6):
        yield f"C{n}", n, [(v, (v + 1) % n) for v in range(n)]
    yield "K23", 5, list(product(range(2), range(2, 5)))
    for width, height in ((2, 2), (2, 3), (3, 3)):
        edges = []
        for r, c in product(range(height), range(width)):
            v = r * width + c
            edges.append((v, r * width + (c + 1) % width))
            edges.append((v, ((r + 1) % height) * width + c))
        yield f"T{width}x{height}", width * height, edges


def fugacity(n, edges, first, rest):
    """Clear the product of all bond denominators, independent of the spin."""
    bonds = [(u, v, t.numerator, t.denominator)
             for (u, v), t in zip(edges, [first] + [rest] * (len(edges) - 1))]
    p = [0] * (n + 1)
    for spins in product((0, 1), repeat=n):
        weight = 1
        for u, v, a, b in bonds:
            weight *= a if spins[u] != spins[v] else b
        p[sum(spins)] += weight
    require(min(p) > 0 and p == p[::-1], "Lee-Yang spin symmetry")
    return p


def cayley(p):
    """Remove a possible simple root at infinity, then expand in y = i*s."""
    infinity = int(sum(p[::2]) == sum(p[1::2]))
    if infinity:
        quotient = [p[0]]
        for c in p[1:-1]:
            quotient.append(c - quotient[-1])
        require(quotient[-1] == p[-1], "inexact division by z+1")
        p = quotient
    d = len(p) - 1
    q = [0] * (d + 1)
    for k, c in enumerate(p):
        for a in range(k + 1):
            for b in range(d - k + 1):
                q[a + b] += c * comb(k, a) * comb(d - k, b) * (-1)**b
    require(not any(q[1::2]), "imaginary Cayley coefficient")
    require(q[-1] != 0, "repeated root at infinity")
    for j in range(2, d + 1, 4):
        q[j] = -q[j]
    return q, infinity


def sturm(q):
    """Return the two sign strings. A constant final gcd proves simplicity."""
    p = list(map(Fraction, q))
    derivative = [k * p[k] for k in range(1, len(p))]
    chain = [p, derivative]
    while len(chain[-1]) > 1:
        remainder, divisor = chain[-2].copy(), chain[-1]
        while len(remainder) >= len(divisor):
            shift = len(remainder) - len(divisor)
            scale = remainder[-1] / divisor[-1]
            for k, c in enumerate(divisor):
                remainder[k + shift] -= scale * c
            while remainder and not remainder[-1]:
                remainder.pop()
        require(bool(remainder), "multiple finite Lee-Yang root")
        chain.append([-c for c in remainder])
    require(chain[-1] and chain[-1][0] != 0, "zero Sturm terminal")

    def signs(endpoint):
        return "".join("+" if f[-1] * endpoint**(len(f) - 1) > 0 else "-"
                       for f in chain)

    return signs(-1), signs(1)


def variations(signs):
    return sum(left != right for left, right in zip(signs, signs[1:]))


def record(graph, first, rest, control=False):
    label, n, edges = graph
    require(first > 0 and rest > 0, "positive bond weights required")
    require((first > 1 if control else first < 1) and (rest < 1 or len(edges) == 1),
            "unexpected coupling regime")
    p = fugacity(n, edges, first, rest)
    q, infinity = cayley(p)
    minus, plus = sturm(q)
    low, high = variations(minus), variations(plus)
    finite = low - high
    degree = len(q) - 1
    require(degree + infinity == n and 0 <= finite <= degree, "root accounting")
    require(finite < degree if control else finite == degree, "Lee-Yang verdict")
    return " ".join(map(str, ("LY", label, first, rest, ",".join(map(str, p)),
                              ",".join(map(str, q)), infinity, minus, plus,
                              low, high, finite)))


def records():
    cases = list(graphs())
    for graph in cases:
        for t in (Fraction(1, 2), Fraction(1, 3), Fraction(2, 3), Fraction(3, 5)):
            yield record(graph, t, t)
    yield record(cases[0], Fraction(2), Fraction(2), control=True)
    yield record(cases[1], Fraction(3, 2), Fraction(4, 5), control=True)
