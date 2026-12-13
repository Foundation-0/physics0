"""Produce independent, exact reference rows for the native kernels."""

from itertools import product
from random import Random

SETTINGS = tuple(product(range(2), repeat=2))
OUTCOMES = tuple(product((-1, 1), repeat=2))
ASSIGNMENTS = tuple(product((1, -1), repeat=4))
COUNT = 8195  # three elements past a multiple of either vector width


def determinant(matrix):
    """Laplace expansion, with no special formula for correlation matrices."""
    if len(matrix) == 1:
        return matrix[0][0]
    return sum((-1) ** j * entry * determinant(
        [row[:j] + row[j + 1:] for row in matrix[1:]])
        for j, entry in enumerate(matrix[0]) if entry)


def principal(matrix, mask):
    keep = [i for i in range(4) if mask & (1 << i)]
    return determinant([[matrix[i][j] for j in keep] for i in keep])


def reference(d, p, a, b, triples):
    if not (1 <= d <= 64 and len(p) == 4 and len(triples) == 4 and
            all(len(t) == 4 and all(0 <= r <= d for r in t) for t in p)):
        raise ValueError("fixture out of range")
    corr = [sum(x * y * n for (x, y), n in zip(OUTCOMES, row)) for row in p]
    if any(abs(n) > d for n in (a, b, *corr, *triples)):
        raise ValueError("out-of-range correlator")
    e, f, g, h = corr
    gram = [[d, a, e, f], [a, d, g, h], [e, g, d, b], [f, h, b, d]]
    minors = [principal(gram, i) for i in range(1, 16)]
    valid = all(sum(row) == d for row in p)
    for party in range(2):
        for setting in range(2):
            for outcome in (1, -1):
                marginal = {sum(n for xy, n in zip(OUTCOMES, row)
                                if xy[party] == outcome)
                            for st, row in zip(SETTINGS, p) if st[party] == setting}
                valid &= len(marginal) == 1
    return (e + f + g - h, triples[3] - sum(triples[:3]), int(valid),
            *minors, int(min(minors) >= 0), int(min(minors) > 0))


def local(counts):
    """Sum deterministic behaviours, including their same-side products."""
    p = [[0] * 4 for _ in SETTINGS]
    a = b = 0
    for vertex, n in zip(ASSIGNMENTS, counts):
        a += n * vertex[0] * vertex[1]
        b += n * vertex[2] * vertex[3]
        for i, (x, y) in enumerate(SETTINGS):
            p[i][OUTCOMES.index((vertex[x], vertex[2 + y]))] += n
    return sum(counts), p, a, b


def unbiased(d, correlators):
    if any((d + c) % 4 for c in correlators) or d % 2:
        raise ValueError("non-integral probability counts")
    return [[(d + x * y * c) // 4 for x, y in OUTCOMES] for c in correlators]


def examples():
    for i, (x, y, z, u, v, w) in enumerate(product((1, -1), repeat=6)):
        counts = [int(j == i % 16) for j in range(16)]
        yield *local(counts), [x*v*w, u*y*w, u*v*z, x*y*z]
    ghz = [-64, -64, -64, 64]
    # All corners of the six-dimensional box of off-diagonal entries.
    for e, f, g, h, a, b in product((-64, 64), repeat=6):
        yield 64, unbiased(64, [e, f, g, h]), a, b, ghz
    # Three equal initial rows on the leading block. The full determinant
    # vanishes, but the {A0,A1,B1} principal determinant is negative.
    yield 64, unbiased(64, [64, 64, 64, -64]), 64, 64, ghz
    for c in range(0, 65, 4):
        yield 64, unbiased(64, [c, c, c, -c]), 0, 0, ghz
    for c, s in ((3, 4), (4, 3)):
        yield 20, unbiased(20, [4*c, 4*s, 4*s, -4*c]), 0, 0, [0] * 4
    # Break each setting sum and each marginal equality in isolation.
    for i in range(4):
        p = [[16] * 4 for _ in SETTINGS]
        p[i][-1] += 1
        yield 64, p, 0, 0, ghz
    for party, setting in SETTINGS:
        p = [[16] * 4 for _ in SETTINGS]
        row = p[setting * (2 if party == 0 else 1)]
        row[0] += 1
        row[2 if party == 0 else 1] -= 1
        yield 64, p, 0, 0, ghz

    rng = Random(1729)
    for i in range(COUNT):
        d = rng.randint(1, 64)
        if i % 4 == 0:
            counts = [0] * 16
            for _ in range(d):
                counts[rng.randrange(16)] += 1
            d, p, a, b = local(counts)
        elif i % 4 == 1:
            d = 2 * rng.randint(1, 32)
            p = unbiased(d, [rng.randrange(-d, d + 1, 4) for _ in SETTINGS])
            a, b = rng.randint(-d, d), rng.randint(-d, d)
        elif i % 4 == 2:
            # Non-signalling tables with independent admissible joint masses.
            margins = [rng.randint(0, d) for _ in range(4)]
            p = []
            for x, y in SETTINGS:
                m, n = margins[x], margins[2 + y]
                k = rng.randint(max(0, m + n - d), min(m, n))
                p.append([k, m-k, n-k, d-m-n+k])
            a, b = rng.randint(-d, d), rng.randint(-d, d)
        else:
            p = []
            for _ in SETTINGS:
                l, m, n = sorted(rng.randint(0, d) for _ in range(3))
                p.append([l, m-l, n-m, d-n])
            a, b = rng.randint(-d, d), rng.randint(-d, d)
        yield d, p, a, b, [rng.randint(-d, d) for _ in range(4)]


def main():
    fixtures = examples()
    coverage = set()
    for _ in range(COUNT):
        d, p, a, b, triples = next(fixtures)
        result = reference(d, p, a, b, triples)
        coverage.add((result[2], *result[-2:]))
        print(d, *(v for row in p for v in row), a, b, *triples, *result)
    if len(coverage) != 6:
        raise ValueError("missing combination of validity and definiteness")


if __name__ == "__main__":
    main()
