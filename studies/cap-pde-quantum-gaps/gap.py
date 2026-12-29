"""Exact finite-size gap checks, with explicit fraction-free LDL witnesses."""
from collections import defaultdict
from itertools import product
from math import comb, gcd, prod
from fractions import Fraction as Q
import json
from pathlib import Path

BASE = Path(__file__).resolve().parent / 'certificates' / 'quantum'


def require(condition, message):
    if not condition:
        raise ValueError('gap: ' + message)


def pivots(a):
    """Return determinants of successive nonsingular principal restrictions.
    d_k / d_prev is the actual k-th pivot. Skip only an all-zero residual row.
    The trailing integer block is d_prev times the current Schur complement.
    """
    n = len(a)
    require(all(len(r) == n for r in a) and
            all(a[i][j] == a[j][i] for i in range(n) for j in range(i)),
            'symmetric square matrix')
    prev = 1
    d = []
    for k, row in enumerate(a):
        b = row[k]
        require(b >= 0, 'negative pivot at ' + str(k))
        d.append(str(b))
        if not b:
            require(not any(a[i][k] for i in range(k + 1, n)), 'nonzero under null pivot')
            continue
        for i in range(k + 1, n):
            r = a[i]
            c = r[k]
            for j in range(k + 1, i + 1):
                r[j], rem = divmod(b * r[j] - c * a[j][k], prev)
                require(rem == 0, 'Bareiss division')
        prev = b
    return d


def diagrams(n, spin, i=0, stack=(), bonds=()):
    """Noncrossing [ij] factors. The 2*spin open strands run to infinity."""
    if i == n:
        if len(stack) == 2 * spin:
            yield tuple(sorted(bonds))
        return
    for k in range(min(len(stack), 2)+1):
        if abs(len(stack) + 2 - 2*k - 2*spin) <= 2 * (n-i-1):
            yield from diagrams(n, spin, i+1, stack[:len(stack)-k]+(i,)*(2-k),
                                bonds+tuple((j, i) for j in stack[len(stack)-k:]))


def poly(n, edges):
    # Expand (x_i y_j - y_i x_j) for each bond. Free legs contribute x_i.
    ans = {(1,)*n: 1}
    for i, j in edges:
        new = defaultdict(int)
        for x, a in ans.items():
            for t, c in ((i, -a), (j, a)):
                new[x[:t]+(x[t]-1,)+x[t+1:]] += c
        ans = new
    return ans


def vectors(n, spin, parity):
    # Reflection also gives the common sign (-1)^(n-spin), absorbed in parity.
    for e in diagrams(n, spin):
        f = tuple(sorted((n-1-j, n-1-i) for i, j in e))
        if e > f or (e == f and parity == -1):
            continue
        v = poly(n, e)
        sign = parity * (-1)**(n-spin)
        if e != f:
            for t, c in list(v.items()):
                v[t[::-1]] += c * sign
        require(all(v.get(t[::-1], 0) == sign*c for t, c in v.items()), 'reflection')
        yield {x: a for x, a in v.items() if a}


def aklt_action(v):
    """Apply 6 H_open in the monomial basis x², xy, y² of squared norms 1, 1/2, 1."""
    w = defaultdict(int)
    for x, a in v.items():
        for i, (u, t) in enumerate(zip(x, x[1:])):
            m = u+t
            for y in (-1, 0, 1):
                if abs(m-y) <= 1:
                    c = 6 if abs(m) == 2 else 3 if m else 4 if y == 0 else 1
                    w[x[:i]+(y, m-y)+x[i+2:]] += a*c
    return {x: a for x, a in w.items() if a}


def block(n, spin, parity, gamma):
    vs = list(vectors(n, spin, parity))
    ws = [aklt_action(v) for v in vs]
    p, q = gamma.numerator, gamma.denominator
    a = [[0]*len(ws) for w in ws]
    indices = defaultdict(list)
    for i, w in enumerate(ws):
        for t, c in w.items():
            indices[t].append((i, c))
    for j, (v, w) in enumerate(zip(vs, ws)):
        row = a[j]
        for t in w.keys() | v.keys():
            # 2^n * 36 q * <v_j, (H² - gamma H)v_i>
            b = (q*w.get(t, 0) - 6*p*v.get(t, 0)) << (n-t.count(0))
            for i, c in indices[t]:
                row[i] += b*c
    divisor = gcd(*(gcd(*row) for row in a)) or 1
    return {'matrix_divisor': divisor,
            'minors': pivots([[x//divisor for x in row] for row in a])}


def weighted(n, gamma, weights):
    require(len(weights) == n-1 and min(weights) > 0, 'positive window weights')
    corr = [sum(a*b for a, b in zip(weights, weights[j:])) for j in range(n-1)]
    require(all(c <= corr[1] for c in corr[2:]), 'distant-pair autocorrelation')
    t = Q((n-1)*(corr[0] - corr[1]), sum(weights)**2)
    gap = (gamma * sum(weights)**2 / (n-1) - corr[0] + corr[1]) / corr[1]
    return dict(weights=weights, correlations=corr, threshold=str(t), gap=str(gap))


AKLT = {
    3: (Q(1, 2), [1, 1]),
    4: (Q(101, 225), [39, 50, 39]),
    5: (Q(50, 121), [27, 37, 37, 27]),
    6: (Q(51, 128), [38, 53, 57, 53, 38]),
    7: (Q(46, 119), [35, 49, 54, 54, 49, 35]),
    8: (Q(11, 29), [73, 102, 113, 116, 113, 102, 73]),
}


def aklt_certificate(n):
    g, tuned = AKLT[n]
    blocks = {}
    # Character completeness check against coefficients of (z^-1+1+z)^n.
    dim = [1]
    for _ in range(n):
        dim = [sum(dim[max(0, j-2):j+1]) for j in range(len(dim)+2)]
    for s in range(n+1):
        bs = [block(n, s, r, g) for r in (1, -1)]
        require(sum(len(b['minors']) for b in bs) == dim[n+s] - (dim+[0])[n+s+1],
                'spin multiplicity')
        blocks[str(s)] = bs
    knabe = weighted(n, g, [1]*(n-1))
    gm = weighted(n, g, [i*(n-i) for i in range(1, n)])
    adapted = weighted(n, g, tuned)
    require(Q(knabe['gap']) == ((n-1)*g-1)/(n-2), 'uniform weights')
    require(Q(gm['threshold']) == Q(6, n*(n+1)), 'GM threshold')
    require(Q(adapted['gap']) >= Q(gm['gap']) >= Q(knabe['gap']) >= 0, 'window ordering')
    if n > 3:
        require(Q(knabe['gap']) > 0, 'open threshold')
    return dict(model='AKLT spin 1', sites=n, gamma=str(g), spin_blocks=blocks,
                knabe=knabe, gm=gm, tuned=adapted)


def product_matrix(a, b):
    return [[sum(u*v for u, v in zip(row, col)) for col in zip(*b)] for row in a]


def projector(b):
    """Qubit edge kernel spanned by 00 and (0 + b 1) tensor (0 + b 1)."""
    d = b*b+2
    t = [0, 1, 1, b]
    P = [[d*int(i == j != 0)-t[i]*t[j] for i in range(4)] for j in range(4)]
    require(product_matrix(P, P) == [[d*x for x in row] for row in P], 'projector')
    return d, P


def pair(b, gamma):
    d, P = projector(b)
    L = [[P[i//2][j//2]*(i%2 == j%2) for i in range(8)] for j in range(8)]
    R = [[P[i%4][j%4]*(i//4 == j//4) for i in range(8)] for j in range(8)]
    require(product_matrix(L, R) != product_matrix(R, L), 'noncommuting pair')
    K = [[x+y for x, y in zip(l, r)] for l, r in zip(L, R)]
    return [[gamma.denominator*x - gamma.numerator*d*y for x, y in zip(row, k)]
            for row, k in zip(product_matrix(K, K), K)]


def square_certificate():
    g = Q(9, 10)
    d = pivots(pair(10, g))
    require(d.count('0') == 2 and 6*g > 5, 'square threshold')
    return dict(model='square qubit', b=10, gamma=str(g), minors=d,
                neighboring_edges=6, gap=str(6*g - 5))


def star(b, gamma):
    """All four incident edges. Bit zero represents the central qubit."""
    d, P = projector(b)
    K = [[0]*32 for _ in range(32)]
    for i, row in enumerate(K):
        for mask in (2, 4, 8, 16):
            x = 2*(i % 2) + int(bool(i & mask))
            for j in range(4):
                out = (i & ~(1 | mask)) + (j // 2) + mask*(j % 2)
                row[out] += P[x][j]
    return [[gamma.denominator*x - gamma.numerator*d*y for x, y in zip(row, k)]
            for row, k in zip(product_matrix(K, K), K)]


STARS = {2: Q(619,1000), 4: Q(7,8), 10: Q(49,50)}


def star_certificate(b):
    g = STARS[b]
    minors = pivots(star(b, g))
    require(minors.count('0') == 2 and 2*g > 1, 'star threshold')
    return dict(model='square qubit star', b=b, gamma=str(g), minors=minors, gap=str(2*g-1))


def aklt_star_obstruction(z, coeff):
    """Test H²-H/2 for spin z/2 in the sector of two spin lowerings."""
    v = {}
    w = defaultdict(Q)
    for x in product(range(3), repeat=z+1):
        if sum(x) != 2:
            continue
        a = coeff[x[0]] if 2 not in x[1:] else 0
        v[x] = a
        for i in range(1, z+1):
            m = x[0]+x[i]
            for u in range(m+1):
                s = (u,) + x[1:i] + (m-u,) + x[i+1:]
                w[s] += a * Q(comb(z,u)*comb(z,m-u), comb(2*z,m))
    value = sum(Q(2*c*c-c*v[x], 2*prod(comb(z,j) for j in x)) for x,c in w.items())
    require(value < 0, 'AKLT star obstruction')
    return dict(z=z, coefficients=coeff, threshold='1/2', form=str(value))


def obstructions():
    w = [0, 1, 0, 1, -1, 0, -1, 0]
    M = pair(4, Q(5, 6))
    negative = sum(w[i]*a*w[j] for i, row in enumerate(M) for j, a in enumerate(row))
    require(negative < 0, 'threshold obstruction')
    # In the one-lowered-spin sector each identical-spin max-spin projector
    # averages the two in-bond positions and fixes the third position.
    v = [1, -2, 1]
    twice_H = [[3, 1, 0], [1, 2, 1], [0, 1, 3]]
    require([sum(x*y for x, y in zip(row, v)) for row in twice_H] == v, 'magnon')
    require(aklt_action({(0,1,1): 1, (1,0,1): -2, (1,1,0): 1}) ==
            {(0,1,1): 3, (1,0,1): -6, (1,1,0): 3}, 'spin-one magnon')
    thresholds = {l: str(Q(2*z-3, 2*z-2)) for l, z in
                  [('chain', 2), ('honeycomb', 3), ('square', 4)]}
    require(all(Q(t) >= Q(1,2) for t in thresholds.values()), 'AKLT obstruction')
    orbit = [0, 25, 0, -1, 0, 17, 5, 0, 0, 0]
    u = [orbit[5*(i % 2) + (i//2).bit_count()] for i in range(32)]
    N = star(1, Q(1,2))
    value = sum(u[i]*a*u[j] for i, row in enumerate(N) for j, a in enumerate(row))
    require(value < 0, 'qubit star obstruction')
    return dict(square_qubit=dict(b=4, threshold='5/6', vector=w, scaled_form=negative),
                square_star=dict(b=1, threshold='1/2', orbit=orbit, scaled_form=value),
                AKLT=dict(pair_eigenvalue='1/2', vector=v, thresholds=thresholds),
                honeycomb_star=aklt_star_obstruction(3, [-2, 3, -3]),
                square_AKLT_star=aklt_star_obstruction(4, [-2, 5, -8]))


def certificates():
    return {**{f'gap_aklt{n}.json': aklt_certificate(n) for n in AKLT},
            **{f'gap_square_star{b}.json': star_certificate(b) for b in STARS},
            'gap_square.json': square_certificate(),
            'gap_obstructions.json': obstructions()}


def serialize(cert):
    return (json.dumps(cert, indent=2, sort_keys=True) + '\n').encode('ascii')


def match(actual, expected):
    require(actual == expected, 'certificate differs from exact recomputation')


def reject(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return 1
    raise RuntimeError('gap mutation accepted')


def negative_tests(certs):
    # Replay math attacks independently of the canonical byte comparisons.
    count = reject(pivots, [[-1]]) + reject(pivots, [[0, 1], [1, 0]])
    count += reject(pivots, [[1, 2], [2, 1]]) + reject(pivots, [[1, 0], [1, 1]])
    count += reject(pivots, pair(4, Q(5, 6)))
    count += reject(pivots, star(1, Q(1, 2)))
    count += reject(aklt_star_obstruction, 4, [1, 0, 0])
    count += reject(block, 3, 2, -1, Q(51, 100))
    count += reject(weighted, 4, Q(1,2), [9, 1, 9])
    count += reject(weighted, 4, Q(1,2), [1, 0, 1])
    count += reject(weighted, 4, Q(1,2), [1, 1])
    for cert in certs.values():
        raw = serialize(cert)
        for bad in [raw+b' ', raw[:-1], b'{"bogus":1}', b'{"b":0,"b":0}', b'null']:
            count += reject(match, bad, raw)
        # Replace every scalar in turn, including every principal minor.
        other = json.loads(raw)
        def visit(node):
            hits = 0
            for key in (node if isinstance(node, dict) else range(len(node))):
                value = node[key]
                if isinstance(value, (dict, list)):
                    hits += visit(value)
                else:
                    node[key] = value+1 if type(value) is int else ('1' if value == '0' else '0')
                    hits += reject(match, other, cert)
                    node[key] = value
            return hits
        count += visit(other)
    print(f'gap mutations rejected: {count}')


def verify(mutations=False):
    expected = certificates()
    require({p.name for p in BASE.glob('gap*.json')} == set(expected), 'file list')
    rows = []
    for name, cert in expected.items():
        match((BASE/name).read_bytes(), serialize(cert))
        if 'gamma' not in cert:
            continue
        knobs = {'local_gap': cert['gamma']}
        if 'sites' in cert:
            case = 'AKLT n=' + str(cert['sites'])
            knobs.update({key: cert[key]['gap'] for key in ('knabe', 'gm', 'tuned')})
        elif cert['model'] == 'square qubit star':
            case = f"square qubit star b={cert['b']}"
            knobs['star_criterion'] = cert['gap']
        else:
            case = 'square qubit b=10'
            knobs['pair_criterion'] = cert['gap']
        for k, v in knobs.items():
            rows.append(dict(kind='gap', case=case, quantity=k, value=v))
    if mutations:
        negative_tests(expected)
    return rows


if __name__ == '__main__':
    for record in verify(mutations=True):
        print(record)
