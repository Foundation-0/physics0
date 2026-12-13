"""Generate labeled Mayer diagrams with individual pressure and star weights."""

from functools import cache
from itertools import combinations
from math import prod


def _classify(adj):
    """Tarjan edge blocks, retaining a bridge as a two-vertex block."""
    order = [-1] * len(adj)
    low = [0] * len(adj)
    stack, blocks = [], []
    cuts = clock = 0

    def visit(v, incoming):
        nonlocal clock, cuts
        order[v] = low[v] = clock
        clock += 1
        children = 0
        for u, edge in adj[v].items():
            if edge == incoming:
                continue
            if order[u] < 0:
                children += 1
                stack.append(edge)
                visit(u, edge)
                low[v] = min(low[v], low[u])
                if low[u] >= order[v]:
                    if incoming or children > 1:
                        cuts |= 1 << v
                    block = 0
                    while not block & edge:
                        block |= stack.pop()
                    blocks.append(block)
            elif order[u] < order[v]:
                stack.append(edge)
                low[v] = min(low[v], order[u])

    visit(0, 0)
    if clock != len(adj):
        return 0, 0, []
    return (1 if cuts else 2), cuts, sorted(blocks)


def _decorations(adj, vertices, core):
    """Split a connected graph into graphs rooted at the vertices of a core.

    Delete edges internal to the core. Each component must meet the core by
    connectedness. If it meets the core twice, this substitution is impossible.
    Otherwise these components are the unique decorations and the deleted
    edges necessarily connect the core.
    """
    parts = {}
    for root in core:
        part = {root}
        todo = [root]
        while todo:
            v = todo.pop()
            for u in adj[v]:
                if u not in vertices or u in part or (v in core and u in core):
                    continue
                if u in core:
                    return None
                part.add(u)
                todo.append(u)
        parts[root] = frozenset(part)
    return parts


def _pressure_terms(adj):
    """Compute n! [rho^n] P(z(rho)) by outer cluster size for this graph."""
    @cache
    def compose(vertices):
        size = len(vertices)
        if size == 1:
            return dict.fromkeys(vertices, 1), [1]
        inverse = dict.fromkeys(vertices, 0)
        terms = [0] * size
        for j in range(2, size + 1):
            for core in combinations(vertices, j):
                parts = _decorations(adj, vertices, core)
                if parts is None:
                    continue
                weight = prod(compose(part)[0][r] for r, part in parts.items())
                terms[j - 1] += weight
                # In rho(z(rho)), the outer cluster has a distinguished
                # vertex r. Solve for the singleton-core term at each r.
                for r in core:
                    inverse[r] -= weight
        # The singleton core of P(z(rho)) can sit at any vertex.
        terms[0] = sum(inverse.values())
        return inverse, terms

    return compose(frozenset(range(len(adj))))[1]


def _star_content(rows, edge_count):
    """Boolean Möbius inversion of the spanning biconnectivity indicator."""
    values = [int(row["class"] == 2) for row in rows]
    for i in range(edge_count):
        bit = 1 << i
        for mask in range(len(values)):
            if mask & bit:
                values[mask] -= values[mask ^ bit]
    for row, value in zip(rows, values):
        row["content"] = value


def generate():
    """Number edges lexicographically, starting with bit zero for (0, 1)."""
    graphs = []
    for n in range(2, 6):
        edges = list(combinations(range(n), 2))
        rows = []
        for mask in range(1 << len(edges)):
            adj = [{} for _ in range(n)]
            for i, (u, v) in enumerate(edges):
                bit = 1 << i
                if mask & bit:
                    adj[u][v] = adj[v][u] = bit
            kind, cuts, blocks = _classify(adj)
            terms = _pressure_terms(adj) if kind else [0] * n
            rows.append({
                "n": n, "mask": mask, "class": kind, "cuts": cuts,
                "blocks": blocks, "terms": [str(t) for t in terms],
            })
        _star_content(rows, len(edges))
        graphs.extend(rows)
    return {"graphs": graphs}
