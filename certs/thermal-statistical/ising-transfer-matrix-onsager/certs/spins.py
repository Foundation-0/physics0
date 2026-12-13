"""Laurent coefficients from the spin definition of the partition sum."""

from collections import Counter
from itertools import product


def partition(rows, columns, torus):
    """Count spin assignments by the sum of their bond products."""
    sites = rows * columns
    bonds = []
    for i in range(sites):
        row, col = divmod(i, columns)
        if col + 1 < columns:
            bonds.append((i, i + 1))
        elif torus:
            bonds.append((i, i - columns + 1))
        if row + 1 < rows:
            bonds.append((i, i + columns))
        elif torus:
            bonds.append((i, col))

    counts = Counter()
    for state in product((-1, 1), repeat=sites):
        counts[sum(state[a] * state[b] for a, b in bonds)] += 1
    return dict(counts)
