"""Verify the square-lattice spectral gaps and the double zero at half filling."""

import json
from math import gcd, isqrt, lcm
from pathlib import Path

TABLE = Path(__file__).resolve().parent / "data" / "centers.jsonl"
FIELDS = ("p", "q", "r", "s_neg", "s_pos")
# One field containing primitive roots of every order in the table.
PRIME = 8 * lcm(*range(2, 30)) + 1


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rejects(function, *args):
    try:
        function(*args)
    except ValueError:
        return 1
    raise ValueError(f"accepted corruption in {function.__name__}")


def verify_center(row, p, q):
    require(type(row) is dict and tuple(row) == FIELDS, "bad center fields")
    require(all(type(n) is int for n in row.values()), "bad center type")
    require((row["p"], row["q"], 2 * row["r"]) == (p, q, q), "wrong center")
    half = q // 2
    labels = [t for t in range(-half, half + 1) if (half - t * p) % q == 0]
    require(labels == [-half, half], "wrong boundary labels")
    for t, s in zip(labels, (row["s_neg"], row["s_pos"])):
        require(half == t * p + s * q, "wrong boundary intercept")


def check_node(phases):
    """Multiply both columns at E=0 in Z[z]/(z^q+1), z = exp(i pi/q)."""
    q = len(phases)
    zero = [0] * q
    one = [1] + [0] * (q - 1)
    sign = (-1) ** (q // 2)
    for top, bottom in ((one, zero), (zero, one)):
        current, previous = top, bottom
        for phase in phases:
            # next = -(z^phase + z^(-phase)) current - previous
            following = [-c for c in previous]
            for j, c in enumerate(current):
                for power in (j + phase, j - phase):
                    wraps, index = divmod(power, q)
                    following[index] += c if wraps % 2 else -c
            previous, current = current, following
        require(current == [sign * c for c in top] and
                previous == [sign * c for c in bottom], "wrong node transfer matrix")


def continuant(potential):
    """Open-chain characteristic polynomial, lowest coefficient first."""
    previous, current = [], [1]
    for v in potential:
        following = [0, *current]
        for i, c in enumerate(current):
            following[i] -= v * c
        for i, c in enumerate(previous):
            following[i] -= c
        previous, current = current, [c % PRIME for c in following]
    return current


def chambers(p, q, root):
    """Trace of the period transfer at k_y=0, plus 2, in the prime field."""
    powers = [pow(root, p * j, PRIME) for j in range(q)]
    potential = [(x + powers[-j]) % PRIME for j, x in enumerate(powers)]
    poly = continuant(potential)
    for i, c in enumerate(continuant(potential[1:-1])):
        poly[i] -= c
    poly[0] += 2
    return [c % PRIME for c in poly]


def squarefree(poly):
    """Euclidean algorithm for gcd(f, f') over the prime field."""
    a = poly.copy()
    b = [i * c % PRIME for i, c in enumerate(poly) if i]
    while b:
        inverse = pow(b[-1], -1, PRIME)
        while len(a) >= len(b):
            shift = len(a) - len(b)
            scale = a[-1] * inverse % PRIME
            for i, c in enumerate(b):
                a[i + shift] = (a[i + shift] - scale * c) % PRIME
            while a and not a[-1]:
                a.pop()
        a, b = b, a
    return len(a) == 1


def check_edges(poly, q):
    require(len(poly) == q + 1 and poly[-1] == 1, "wrong characteristic degree")
    require(not any(poly[(q + 1) % 2::2]), "wrong energy parity")
    for endpoint in (-4, 4):
        f = poly.copy()
        f[0] = (f[0] - endpoint) % PRIME
        if q % 2 == 0 and endpoint == 4 * (-1) ** (q // 2):
            require(f[0] == f[1] == 0 and f[2] != 0, "wrong central multiplicity")
            f = f[2:]
        require(squarefree(f), "repeated band edge")


def main():
    require(all(PRIME % d for d in range(2, isqrt(PRIME) + 1)), "composite modulus")
    lines = TABLE.read_bytes().splitlines(keepends=True)
    fluxes = gaps = centers = rejected = 0
    for q in range(2, 30):
        root = pow(31, (PRIME - 1) // q, PRIME)
        require(pow(root, q, PRIME) == 1 and
                all(pow(root, i, PRIME) != 1 for i in range(1, q)), "root order")
        for p in range(1, q):
            if gcd(p, q) != 1:
                continue
            poly = chambers(p, q, root)
            if q == 2:
                require(poly == [PRIME - 4, 0, 1], "pi-flux dispersion")
            check_edges(poly, q)
            fluxes += 1
            gaps += q - 1
            if q % 2:
                continue
            require(centers < len(lines), "missing center")
            line = lines[centers]
            row = json.loads(line)
            verify_center(row, p, q)
            canonical = json.dumps(row, separators=(",", ":")).encode("ascii") + b"\n"
            require(line == canonical, "noncanonical center")
            # k_y = pi/2, with phases measured in units of pi/q.
            phases = [q // 2 + 2 * p * j for j in range(q)]
            check_node(phases)
            centers += 1
            gaps -= 1
            for key in FIELDS:
                rejected += rejects(verify_center, {**row, key: row[key] + 1}, p, q)
            phases[0] += 1
            rejected += rejects(check_node, phases)

    require(centers == len(lines), "extra center")
    require((fluxes, gaps, centers) == (269, 5004, 87), "coverage")
    # Wrong endpoint, a fourfold zero, and a repeated noncentral root at E=1.
    rejected += rejects(check_edges, [4, 0, 1], 2)
    rejected += rejects(check_edges, [4, 0, 0, 0, 1], 4)
    rejected += rejects(check_edges, [0, PRIME - 5, 0, 0, 0, 1], 5)
    print(f"spectrum fluxes={fluxes} open_gaps={gaps} dirac_centers={centers} "
          f"mutations_rejected={rejected}")


if __name__ == "__main__":
    main()
