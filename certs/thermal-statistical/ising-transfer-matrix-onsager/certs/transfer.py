"""Column transfer in the formal variable q with q^2 = x."""

from collections import defaultdict


def _step(vector, powers):
    """Multiply a row of Laurent polynomials by T_ij = q^powers[i][j]."""
    result = [defaultdict(int) for _ in vector]
    for source, poly in enumerate(vector):
        for target, shift in enumerate(powers[source]):
            for degree, coeff in poly.items():
                result[target][degree + shift] += coeff
    return result


def partition(rows, columns, torus):
    """Evaluate tr(T^columns) or v^T T^(columns-1) v exactly."""
    states = range(1 << rows)
    vertical = []
    for state in states:
        changes = ((state ^ (state >> 1)) & ((1 << (rows - 1)) - 1)).bit_count()
        value = rows - 1 - 2 * changes
        if torus:
            value += 1 - 2 * ((state ^ (state >> (rows - 1))) & 1)
        vertical.append(value)

    # Each column gives half its internal interaction to each adjacent step.
    powers = [
        [vertical[i] + vertical[j] + 2 * (rows - 2 * (i ^ j).bit_count())
         for j in states]
        for i in states
    ]
    result = defaultdict(int)
    if torus:
        for start in states:
            vector = [{} for _ in states]
            vector[start] = {0: 1}
            for _ in range(columns):
                vector = _step(vector, powers)
            for degree, coeff in vector[start].items():
                result[degree] += coeff
    else:
        vector = [{shift: 1} for shift in vertical]
        for _ in range(columns - 1):
            vector = _step(vector, powers)
        for shift, poly in zip(vertical, vector):
            for degree, coeff in poly.items():
                result[degree + shift] += coeff

    if any(degree % 2 for degree in result):
        raise ValueError("half-integral power after boundary contraction")
    return {degree // 2: coeff for degree, coeff in result.items()}
