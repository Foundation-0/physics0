"""Closed-edge sets from a spanning tree and the van der Waerden expansion."""

from collections import defaultdict
from math import comb


def closed(rows, columns, torus):
    """Enumerate the cycle space once, retaining both winding parities.

    The two bits for site i label the outgoing east and south bonds. On an
    open edge of the rectangle the missing bonds leave unused bits.
    """
    # Tree paths from the top left follow the first row, then go down.
    paths = [0]
    for i in range(1, rows * columns):
        if i < columns:
            paths.append(paths[i - 1] | (1 << (2 * (i - 1))))
        else:
            above = i - columns
            paths.append(paths[above] | (1 << (2 * above + 1)))

    # Each non-tree bond closes one cycle and occurs in no other generator.
    cycles = []
    for row in range(1, rows):
        for col in range(columns - 1):
            i = row * columns + col
            cycles.append(paths[i] ^ paths[i + 1] ^ (1 << (2 * i)))

    east = south = 0
    sectors = {"00": set()}
    if torus:
        sectors.update({"01": set(), "10": set(), "11": set()})
        for start in range(0, rows * columns, columns):
            end = start + columns - 1
            edge = 1 << (2 * end)
            east |= edge
            cycles.append(paths[start] ^ paths[end] ^ edge)
        for col in range(columns):
            bottom = (rows - 1) * columns + col
            edge = 1 << (2 * bottom + 1)
            south |= edge
            cycles.append(paths[col] ^ paths[bottom] ^ edge)

    # Check the vertex boundary of every basis vector. It is linear over F_2.
    for cycle in cycles:
        odd = 0
        bits = cycle
        while bits:
            edge = bits & -bits
            i, direction = divmod(edge.bit_length() - 1, 2)
            row, col = divmod(i, columns)
            if direction:
                j = ((row + 1) % rows) * columns + col
            else:
                j = row * columns + (col + 1) % columns
            odd ^= (1 << i) ^ (1 << j)
            bits ^= edge
        if odd:
            raise ValueError("nonzero boundary of cycle generator")

    # Consecutive Gray words differ in the least significant set bit of k.
    mask = 0
    sectors["00"].add(mask)
    for k in range(1, 1 << len(cycles)):
        mask ^= cycles[(k & -k).bit_length() - 1]
        horizontal = (mask & east).bit_count() % 2
        vertical = (mask & south).bit_count() % 2
        sectors[("00", "01", "10", "11")[2 * horizontal + vertical]].add(mask)
    return sectors


def expand(vertices, edges, sectors):
    """Expand 2^(V-E) sum_k h_k (x-x^-1)^k (x+x^-1)^(E-k)."""
    h = [0] * (edges + 1)
    for masks in sectors.values():
        for mask in masks:
            h[mask.bit_count()] += 1

    raw = defaultdict(int)
    for k, count in enumerate(h):
        if not count:
            continue
        for a in range(k + 1):
            signed = count * (-1) ** a * comb(k, a)
            for b in range(edges - k + 1):
                raw[edges - 2 * (a + b)] += signed * comb(edges - k, b)

    coefficients = {}
    for exponent, numerator in raw.items():
        value, remainder = divmod(numerator << vertices, 1 << edges)
        if remainder or value < 0:
            raise ValueError("invalid Laurent coefficient from closed-edge expansion")
        if value:
            coefficients[exponent] = value
    return h, coefficients
