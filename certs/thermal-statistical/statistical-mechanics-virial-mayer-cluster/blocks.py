"""Independent graph and formal-series replay. No generator imports."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import factorial


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def connected(vertices, edges):
    # The component of any vertex is the least set closed under adjacency.
    seen = {min(vertices)}
    while True:
        larger = seen.copy()
        for a, b in edges:
            if a in seen and b in vertices:
                larger.add(b)
            if b in seen and a in vertices:
                larger.add(a)
        if seen == larger:
            return seen == vertices
        seen = larger


def articulations(vertices, edges):
    return {v for v in vertices if not connected(vertices - {v}, edges)}


def maximal_blocks(vertices, edges):
    # Descending inclusion, with K2 allowed.
    found = []
    for k in range(len(vertices), 1, -1):
        for group in combinations(vertices, k):
            subset = set(group)
            if any(subset <= old for old in found):
                continue
            if connected(subset, edges) and not articulations(subset, edges):
                found.append(subset)
    return found


def pressure(n, blocks, cuts):
    """Signed outer-order polynomial from the block-cut tree."""
    if not blocks:
        return [0] * n
    if not cuts:
        return [-n] + [0] * (n - 2) + [1]
    coefficients = [1]  # divide out one power of x
    for block in blocks:
        # A leaf block may instead decorate its sole cut with sign -1.
        expanded = [0] * (len(block) - 1) + coefficients
        if len(block & cuts) == 1:
            for i, a in enumerate(coefficients):
                expanded[i] -= a
        coefficients = expanded
    return coefficients


def shape(block, edges):
    """A symbol for each unlabeled block integral, independent of labels."""
    return min("".join("1" if (min(a, b), max(a, b)) in edges else "0"
                       for a, b in combinations(order, 2))
               for order in permutations(block))


def add(target, polynomial, scale=1):
    for monomial, value in polynomial.items():
        target[monomial] = target.get(monomial, 0) + scale * value
        if not target[monomial]:
            del target[monomial]


def multiply(left, right):
    product = {}
    for a, x in left.items():
        for b, y in right.items():
            add(product, {tuple(sorted(a + b)): x * y})
    return product


def revert(cluster):
    """Solve rho = sum j b_j z^j by degree, over a sparse polynomial ring."""
    limit = len(cluster) - 1
    # powers[j][m] is [rho^m] z(rho)^j. There is no constant term in z.
    powers = [[{} for _ in cluster] for _ in cluster]
    powers[1][1] = {(): Q(1)}
    result = {}
    for m in range(2, limit + 1):
        for j in range(2, m + 1):
            for left in range(j - 1, m):
                add(powers[j][m], multiply(powers[j - 1][left], powers[1][m - left]))
            add(powers[1][m], multiply(cluster[j], powers[j][m]), -j)
        result[m] = [multiply(cluster[j], powers[j][m]) for j in range(1, m + 1)]
    return result


def log_egf(n):
    # n! [x^n] log(1 + A), A = sum_{j>0} 2^choose(j,2) x^j / j!
    a = [Q(2**(j * (j - 1) // 2), factorial(j)) for j in range(n + 1)]
    power = [Q(1)] + [Q(0)] * n
    coefficient = 0
    for j in range(1, n + 1):
        power = [sum(a[k] * power[i - k] for k in range(1, i + 1))
                 for i in range(n + 1)]
        coefficient += Q((-1)**(j + 1), j) * power[n]
    answer = coefficient * factorial(n)
    require(answer.denominator == 1, "nonintegral graph count")
    return answer.numerator


def reference():
    """Construct expected records without using stored counts or classifications."""
    graphs, virial = [], []
    cluster = [{}, {(): Q(1)}]
    generic = revert(cluster + [{(f"b{j}",): Q(1)} for j in range(2, 6)])
    known = {2: (1, 1), 3: (4, 1), 4: (38, 10), 5: (728, 238)}
    tree_types = {2: {}, 3: {"112": 3}, 4: {"1113": 4, "1122": 12},
                  5: {"11114": 5, "11123": 60, "11222": 60}}
    by_order = {}
    for n in range(2, 6):
        vertices = set(range(n))
        pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]
        total = 2**len(pairs)
        rows, contents = [], []
        counts, by_edges, trees = Counter(), Counter(), Counter()
        scale = Q(1, factorial(n))
        cluster.append({})
        beta = {}
        by_order[n] = [{} for _ in range(n)]
        for mask in range(total):
            edges = {e for i, e in enumerate(pairs) if (mask >> i) & 1}
            cuts, blocks, kind = set(), [], 0
            if connected(vertices, edges):
                cuts = articulations(vertices, edges)
                blocks = maximal_blocks(vertices, edges)
                kind = 1 if cuts else 2
            counts[kind] += 1
            block_masks = sorted(sum(1 << i for i, (a, b) in enumerate(pairs)
                                     if (a, b) in edges and a in block and b in block)
                                 for block in blocks)
            if kind:
                require(sum(block_masks) == mask and len(blocks) > 0, "block partition")
                require((len(blocks) == 1) == (kind == 2), "invalid block count")

            # Triangular zeta solve: every Mayer monomial must be recovered.
            content = int(kind == 2)
            sub = mask
            while sub:
                sub = (sub - 1) & mask
                content -= contents[sub]
            contents.append(content)
            terms = pressure(n, blocks, cuts)
            require(len(terms) == n and sum(terms) == (1 - n) * (kind == 2),
                    f"pressure residual at {(n, mask)}")
            require(sum(j * a for j, a in enumerate(terms, 1)) == 0,
                    f"density residual at {(n, mask)}")
            rows.append(dict(n=n, mask=mask, cuts=sum(2**v for v in cuts),
                             blocks=block_masks, terms=list(map(str, terms)),
                             content=content, **{"class": kind}))
            if not kind:
                continue
            weight = tuple(sorted(shape(b, edges) for b in blocks))
            add(cluster[n], {weight: scale})
            for j, a in enumerate(terms):
                add(by_order[n][j], {weight: a * scale})
            if kind == 2:
                by_edges[str(len(edges))] += 1
                add(beta, {weight: Q(1, factorial(n - 1))})
            elif len(blocks) == n - 1:
                degrees = sorted(sum(v in b for b in blocks) for v in vertices)
                trees["".join(map(str, degrees))] += 1

        graphs.extend(rows)
        log = log_egf(n)
        require((log, counts[2]) == known[n] and log == total - counts[0], "EGF or star count")
        require(n != 4 or by_edges == {"4": 3, "5": 6, "6": 1}, "four-vertex stars")
        require(trees == tree_types[n], "labeled tree counts")
        formula, composed = {}, {}
        for outer in generic[n]:
            add(formula, outer)
        for outer in by_order[n]:
            add(composed, outer)
        factor = Q(1 - n, n)
        require(composed == {k: factor * v for k, v in beta.items()}, "star residual")
        # The edge integral is 2 b_2. Omit K2 here, since it is irreducible.
        tree = ("1",) * (n - 1)
        unit = 2**(n - 1) if n > 2 else 0
        raw = cluster[n].get(tree, 0) * unit
        wrong = by_order[n][-1].get(tree, 0) * (1 - n) * unit
        actual = composed.get(tree, 0) * unit
        require(n == 2 or (wrong != actual and raw != actual and actual == 0),
                "missing reducible-tree obstruction")
        virial.append(dict(
            n=n, all=total, connected=log, log_egf=log, reducible=counts[1],
            star=counts[2], stars_by_edges=dict(by_edges),
            virial={"*".join(k): str(v) for k, v in formula.items()},
            beta_factor=str(factor), reducible_trees=dict(trees),
            tree_in_cluster=str(raw), tree_if_all_connected=str(wrong),
            tree_after_inversion=str(actual),
        ))

    require(revert(cluster) == by_order, "labeled and ordinary series disagree by outer order")
    return {"graphs": graphs, "virial": virial}
