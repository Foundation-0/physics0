"""Finite protocols. Quench first, then evolve with the new Gibbs weights."""

from fractions import Fraction
from itertools import product

from exact import require


PROTOCOLS = {
    "erase": ((1, 1), (3, 1), (1, 1)),
    "three": ((1, 2, 1), (3, 1, 2), (1, 1, 2), (2, 2, 1)),
    "four": ((1, 1, 1, 1), (1, 2, 2, 3), (3, 2, 1, 2), (2, 1, 1, 2)),
    "scale": ((1, 2, 1), (2, 4, 2), (3, 6, 3), (4, 8, 4)),
    "broken": ((1, 1), (3, 1), (1, 1)),
}


def kernel(target, full_refresh, corrupt):
    """Each row mixes a point mass and the destination Gibbs distribution."""
    rows = []
    for i in range(len(target)):
        if corrupt and i == 1:
            row = (Fraction(1, 2), Fraction(1, 2))
        elif full_refresh:
            row = target
        else:
            row = tuple((p + int(i == j)) / 2 for j, p in enumerate(target))
        require(sum(row) == 1 and min(row) > 0, "transition row")
        rows.append(row)
    return rows


def bounds(p, q):
    """Enclose p ln(p/q) - p + q. The curvature is at least 1/max(p,q)
    throughout the segment from q to p. The upper bound uses ln(u) <= u - 1.
    """
    require(p > 0 and q > 0, "common positive support")
    square = (p - q) ** 2
    low, high = square / (2 * max(p, q)), square / q
    require(0 <= low <= high and (low == 0) == (p == q), "KL enclosure")
    return low, high


def vector(values):
    return ",".join(map(str, values))


def protocol(name, weights):
    n = len(weights[0])
    steps = len(weights) - 1
    require(all(len(row) == n and min(row) > 0 for row in weights), "Boltzmann weights")
    gibbs = [tuple(Fraction(w, sum(row)) for w in row) for row in weights]
    target = Fraction(sum(weights[-1]), sum(weights[0]))
    broken = name == "broken"
    kernels = []
    bad_pairs = 0
    for t in range(1, steps + 1):
        matrix = kernel(gibbs[t], n == 2 and t == 1, broken and t == 1)
        for i in range(n):
            for j in range(i):
                if weights[t][i] * matrix[i][j] != weights[t][j] * matrix[j][i]:
                    bad_pairs += 1
        kernels.append(matrix)
    require(bad_pairs == int(broken), "detailed balance")

    forward = reverse = jarzynski = low = high = Fraction(0)
    endpoint = [Fraction(0)] * n
    count = violations = 0
    for path in product(range(n), repeat=steps + 1):
        pf, pr = gibbs[0][path[0]], gibbs[-1][path[-1]]
        work_factor = Fraction(1)
        for t, (i, j) in enumerate(zip(path, path[1:])):
            work_factor *= Fraction(weights[t + 1][i], weights[t][i])
            pf *= kernels[t][i][j]
        # The reversed chain moves *before* each reverse quench.
        for t in reversed(range(steps)):
            pr *= kernels[t][path[t + 1]][path[t]]
        if pf * work_factor != pr * target:
            violations += 1
        count += 1
        forward += pf
        reverse += pr
        endpoint[path[-1]] += pf
        jarzynski += pf * work_factor
        a, b = bounds(pf, pr)
        low += a
        high += b

    require(count == n ** (steps + 1) and forward == reverse == 1, "path mass")
    require(violations == (4 if broken else 0), "Crooks ratio")
    residual = jarzynski - target
    require(residual == (Fraction(1, 12) if broken else 0), "Jarzynski residual")
    end_low = end_high = Fraction(0)
    for p, q in zip(endpoint, gibbs[-1]):
        a, b = bounds(p, q)
        end_low += a
        end_high += b
    if not broken:
        # All paths have positive mass, so pathwise work is constant iff
        # each quench preserves all Gibbs probabilities.
        reversible = all(row == gibbs[0] for row in gibbs)
        require((low == 0) == reversible == (name == "scale"), "KL equality")
    if name == "erase":
        # Equal initial and final energies make the two divergences
        # beta times the mean work and the entropy lost, respectively.
        require(weights[0] == weights[-1] == (1, 1), "cyclic bit Hamiltonian")
        require(endpoint == [Fraction(5, 8), Fraction(3, 8)], "partial reset")
        require(low > end_high >= end_low > 0, "Landauer bound")

    fields = (
        "DRIVE", name, n, steps, vector(w for row in weights for w in row),
        count, bad_pairs, violations, forward, reverse, target, jarzynski,
        residual, low, high, vector(endpoint), end_low, end_high,
    )
    return " ".join(map(str, fields))


def records():
    for name, weights in PROTOCOLS.items():
        yield protocol(name, weights)
