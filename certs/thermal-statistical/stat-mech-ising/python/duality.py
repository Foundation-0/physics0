"""Edge-indexed dual maps, Kramers–Wannier identities and random clusters."""

from itertools import combinations, product
from math import comb

from exact import require


def _vector(values):
    return ",".join(map(str, values))


def _dual_pairs():
    # Cube corners are binary words. An edge lies on two fixed-coordinate faces.
    cube, octa = [], []
    for corner in range(8):
        for axis in range(3):
            if corner & (1 << axis):
                continue
            cube.append((corner, corner | (1 << axis)))
            octa.append(tuple(2 * k + ((corner >> k) & 1) for k in range(3) if k != axis))
    yield "cube", 8, cube, 6, octa, [0]
    yield "octahedron", 6, octa, 8, cube, [0]

    tetra = list(combinations(range(4), 2))
    faces = [tuple(k for k in range(4) if k not in edge) for edge in tetra]
    yield "tetrahedron", 4, tetra, 4, faces, [0]

    # W4 has four triangles and a square outer face (index 4).
    wheel = [(i, (i + 1) % 4) for i in range(4)] + [(i, 4) for i in range(4)]
    faces = [(i, 4) for i in range(4)] + [((i - 1) % 4, i) for i in range(4)]
    yield "wheel4", 5, wheel, 5, faces, [0]

    for size in (2, 3):
        # Face (x,y) has (x,y) as its top-left corner. Retain parallel bonds.
        edges, faces = [], []
        row = column = 0
        for y, x in product(range(size), repeat=2):
            i = y * size + x
            if y == 0:
                row |= 1 << len(edges)
            edges.append((i, y * size + (x + 1) % size))
            faces.append((i, ((y - 1) % size) * size + x))
            if x == 0:
                column |= 1 << len(edges)
            edges.append((i, ((y + 1) % size) * size + x))
            faces.append((i, y * size + (x - 1) % size))
        yield f"torus{size}", size**2, edges, size**2, faces, [0, row, column, row ^ column]


def _cuts(vertices, edges):
    for spins in range(1 << vertices):
        yield sum((((spins >> a) ^ (spins >> b)) & 1) << j
                  for j, (a, b) in enumerate(edges))


def _even_masks(edges):
    # Binary reflected Gray order toggles the edge at the least set bit of i.
    ends = [(1 << a) ^ (1 << b) for a, b in edges]
    odd = 0
    for i in range(1 << len(edges)):
        if i:
            odd ^= ends[(i & -i).bit_length() - 1]
        if odd == 0:
            yield i ^ (i >> 1)


def _kw(name, n, edges, f, dual, twists):
    m = len(edges)
    require(len(dual) == m and n - m + f == (2 if len(twists) == 1 else 0),
            "Euler characteristic")
    cut, even = [0] * (m + 1), [0] * (m + 1)
    for mask in _cuts(n, edges):
        cut[mask.bit_count()] += 1
    masks = set(_even_masks(edges))
    for mask in masks:
        even[mask.bit_count()] += 1
    require(len(masks) == 1 << (m - n + 1), "cycle dimension")

    # Compare labelled edge subsets, not just their cardinalities.
    walls, counts = [], {}
    for twist in twists:
        sector = [0] * (m + 1)
        for mask in _cuts(f, dual):
            wall = mask ^ twist
            counts[wall] = counts.get(wall, 0) + 1
            sector[wall.bit_count()] += 1
        walls.append(sector)
    require(counts.keys() == masks and all(v == 2 for v in counts.values()),
            "dual walls must cover each even set twice")
    require(all(sum(s[j] for s in walls) == 2 * even[j] for j in range(m + 1)),
            "dual spin multiplicity")

    # Expand the cleared high-temperature side in the cut variable.
    high = [0] * (m + 1)
    for k, number in enumerate(even):
        if not number:
            continue
        for a in range(k + 1):
            for b in range(m - k + 1):
                high[a + b] += number * (-1)**a * comb(k, a) * comb(m - k, b)
    require(all((1 << n) * h == (1 << m) * c for h, c in zip(high, cut)),
            "cleared Kramers-Wannier transform")
    return " ".join([f"KW {name} {n} {m} {f}", *map(_vector, [even, cut, *walls])])


def _fixed():
    # A pair (a,b) denotes a + b sqrt(2).
    def times(p, q):
        a, b = p
        c, d = q
        return a*c + 2*b*d, a*d + b*c

    def plus(p, q):
        return p[0] + q[0], p[1] + q[1]

    x, inv = (-1, 1), (1, 1)
    one = (1, 0)
    a, b = x
    require(a < 0 < b and a**2 < 2*b**2 < (1-a)**2, "fixed point in (0,1)")
    require(plus(times(x, x), plus(x, x)) == one, "fixed quadratic")
    require(times(x, inv) == one and plus(inv, times((-1, 0), x)) == (2, 0),
            "sinh(2K) = 1")

    # The determinant gives the sign of f(a)-f(b) divided by a-b
    # once both denominators are positive. The square proves bijectivity.
    a, b, c, d = -1, 1, 1, 1
    det = a*d - b*c
    square = (a*a + b*c, a*b + b*d, c*a + d*c, c*b + d*d)
    require(d > 0 and c + d > 0 and b == d and a + b == 0, "interval endpoints")
    require(det < 0 and square == (2, 0, 0, 2), "decreasing involution")
    require(times(x, plus(times((c, 0), x), (d, 0))) == plus(times((a, 0), x), (b, 0)),
            "self-dual coupling")
    return f"KW fixed {_vector(x)} {_vector(inv)} {det} {_vector(square)}"


def _fk_graphs():
    yield "k4", 4, list(combinations(range(4), 2))
    for n in (4, 5):
        yield f"c{n}", n, [(i, (i + 1) % n) for i in range(n)]
    yield "k23", 5, list(product(range(2), range(2, 5)))
    for n in (3, 4):
        rims = [(k + i, k + (i + 1) % n) for k in (0, n) for i in range(n)]
        yield f"prism{n}", 2 * n, rims + [(i, n + i) for i in range(n)]
    # Delete vertex 9 of the usual outer pentagon / inner pentagram drawing.
    petersen = [(i, (i + 1) % 5) for i in range(5)]
    petersen += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    petersen += [(i, 5 + i) for i in range(5)]
    yield "petersen9", 9, [edge for edge in petersen if 9 not in edge]


def _components(n, edges, subset):
    labels = list(range(n))
    for j, (a, b) in enumerate(edges):
        if subset & (1 << j):
            old, new = labels[a], labels[b]
            if old != new:
                labels = [new if label == old else label for label in labels]
    return len(set(labels))


def _prior_neighbors(n, edges):
    earlier = [[] for _ in range(n)]
    for a, b in edges:
        earlier[max(a, b)].append(min(a, b))
    return earlier


def _potts(n, edges):
    # Assign each new color its index of discovery. A partition into b
    # blocks then represents q(q-1)...(q-b+1) distinct labelled colorings.
    m = len(edges)
    earlier = _prior_neighbors(n, edges)
    histogram = [[0] * (m + 1) for _ in range(5)]
    labels = [0] * n

    def visit(i, blocks, equal):
        if i == n:
            histogram[blocks][equal] += 1
            return
        for label in range(min(blocks + 1, 4)):
            labels[i] = label
            matched = sum(labels[j] == label for j in earlier[i])
            visit(i + 1, max(blocks, label + 1), equal + matched)

    visit(0, 0, 0)
    for q in (3, 4):
        coeff = [0] * (m + 1)
        multiplicity = 1
        for blocks in range(1, q + 1):
            multiplicity *= q - blocks + 1
            for equal, count in enumerate(histogram[blocks]):
                for k in range(equal + 1):
                    coeff[k] += multiplicity * count * comb(equal, k)
        yield coeff


def _proper(n, edges, q):
    earlier = _prior_neighbors(n, edges)
    colors = [0] * n

    def extend(i):
        if i == n:
            return 1
        total = 0
        for color in range(q):
            if all(colors[j] != color for j in earlier[i]):
                colors[i] = color
                total += extend(i + 1)
        return total

    return extend(0)


def _fk(name, n, edges):
    m = len(edges)
    cluster = [[0] * (m + 1) for _ in range(3)]
    for subset in range(1 << m):
        count = _components(n, edges, subset)
        for q, coeff in enumerate(cluster, 2):
            coeff[subset.bit_count()] += q**count

    spin = [0] * (m + 1)
    for mask in _cuts(n, edges):
        equal = m - mask.bit_count()
        for k in range(equal + 1):
            spin[k] += comb(equal, k)
    require(spin == cluster[0], "FK spin polynomial")
    require(list(_potts(n, edges)) == cluster[1:], "Potts spin polynomials")
    chromatic = [_proper(n, edges, q) for q in (2, 3, 4)]
    for coeff, expected in zip(cluster, chromatic):
        require(sum(coeff[::2]) - sum(coeff[1::2]) == expected, "chromatic limit")
    return " ".join([f"FK {name} {n} {m}", *map(_vector, [*cluster, chromatic])])


def records():
    for graph in _dual_pairs():
        yield _kw(*graph)
    yield _fixed()
    for graph in _fk_graphs():
        yield _fk(*graph)
