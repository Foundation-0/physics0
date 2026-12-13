"""Cut polynomials, transfer traces and spin insertions in one dimension."""
from math import comb

from exact import require


def vector(coeff):
    return ",".join(map(str, coeff))


def row_costs(width):
    # Entry (a,b) is x raised to the internal cut of a plus the cut to b.
    states = range(1 << width)
    table = []
    for a in states:
        rotate = (a >> 1) | ((a & 1) << (width - 1))
        row = (a ^ rotate).bit_count()
        table.append([row + (a ^ b).bit_count() for b in states])
    return table


def trace(cost, height):
    # Compute each diagonal entry by propagating one basis vector. Keys are
    # (current row, total degree). Multiplication by a monomial shifts degree.
    total_degree = height * max(map(max, cost))
    out = [0] * (total_degree + 1)
    for start in range(len(cost)):
        column = {(start, 0): 1}
        for _ in range(height):
            new = {}
            for (a, d), weight in column.items():
                for b, shift in enumerate(cost[a]):
                    key = b, d + shift
                    new[key] = new.get(key, 0) + weight
            column = new
        for (end, d), weight in column.items():
            if start == end:
                out[d] += weight
    return out


def spin_sum(width, height):
    sites = width * height
    edges = [(i, (i + width) % sites) for i in range(sites)]
    if width > 1:
        for i in range(sites):
            x = i % width
            edges.append((i, i - x + (x + 1) % width))
    histogram = [0] * (len(edges) + 1)
    signed = [[0] * (height + 1) for _ in range(height - 1)] if width == 1 else []
    for bits in range(1 << sites):
        cut = sum(((bits >> a) ^ (bits >> b)) & 1 for a, b in edges)
        histogram[cut] += 1
        for r, poly in enumerate(signed, 1):
            poly[cut] += -1 if (bits ^ (bits >> r)) & 1 else 1
    require(histogram[0] == 2 and sum(histogram) == 1 << sites, "ground states or mass")
    return histogram, signed


def product_of_modes(n, r):
    """(1+x)^(n-r) (1-x)^r in ascending order."""
    out = [0] * (n + 1)
    for a in range(n - r + 1):
        for b in range(r + 1):
            out[a + b] += comb(n - r, a) * comb(r, b) * (-1)**b
    return out


def chain(cost):
    # Starting with spin +1, propagate both endpoints and take the sum and
    # difference. The linear factors at r=1 are the transfer eigenvalues.
    same, other = [1], [0]
    for r in range(1, 17):
        paths = [[0] * (r + 1) for _ in range(2)]
        for a, poly in enumerate((same, other)):
            for b in range(2):
                for d, value in enumerate(poly):
                    paths[b][d + cost[a][b]] += value
        same, other = paths
        den = [a + b for a, b in zip(same, other)]
        num = [a - b for a, b in zip(same, other)]
        require(den == product_of_modes(r, 0) and num == product_of_modes(r, r),
                "chain correlation")
        if r == 1:
            plus, minus = den, num
        if r == 2:
            gap = [a - b for a, b in zip(den, num)]
            require(gap == [0, 4, 0], "difference of squared eigenvalues")
    return "CHAIN " + " ".join(map(vector, (plus, minus, gap, den, num)))


def records():
    matrices = {width: row_costs(width) for width in range(1, 5)}
    for width, rows in matrices.items():
        yield f"TM {width} " + vector(d for row in rows for d in row)
    yield chain(matrices[1])
    sizes = [(1, n) for n in range(3, 17)]
    sizes += [(2, 2), (2, 3), (2, 4), (3, 3), (3, 4), (4, 4)]
    for width, height in sizes:
        z, signed = spin_sum(width, height)
        traced = trace(matrices[width], height)
        # A row of odd width cannot cut every horizontal bond.
        require(len(traced) <= len(z), "trace degree")
        traced.extend([0] * (len(z) - len(traced)))
        require(traced == z, "transfer trace")
        if width > 1:
            yield f"TORUS {width} {height} {vector(z)}"
            continue
        n = height
        require(z == [(1 + (-1)**k) * comb(n, k) for k in range(n + 1)],
                "ring binomial form")
        modes = [product_of_modes(n, r) for r in range(1, n)]
        for r, poly in enumerate(signed, 1):
            direct = modes[r-1]
            wrapped = modes[n-r-1]
            require(poly == [a + b for a, b in zip(direct, wrapped)], "ring correlation")
        yield f"RING {n} " + " ".join(map(vector, [z, *signed]))
