"""Exact Anderson bounds by rational spin and spatial symmetry reduction."""
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import json


def check(ok, why):
    if not ok:
        raise ValueError(why)


def spin_links(n, k):
    """All ballot words with k right endpoints, yielding link states."""
    for close in combinations(range(n), k):
        stack, pairs = [], []
        for i in range(n):
            if i not in close:
                stack.append(i)
            elif stack:
                pairs.append((stack.pop(), i))
            else:
                break
        else:
            yield tuple(sorted(pairs))


def reverse(pairs, n):
    return tuple(sorted((n-1-j, n-1-i) for i, j in pairs))


@cache
def link_vector(pairs):
    """Down-spin set encoded in little-endian bits. Unmatched sites are up."""
    v = {0: 1}
    for a, b in pairs:
        v = {s | (1 << i): x*sign
             for s, x in v.items() for i, sign in ((a, 1), (b, -1))}
    return v


@cache
def blocks(n):
    split = []
    for k in range(n//2 + 1):
        links = list(spin_links(n, k))
        dim = comb(n, k) - (comb(n, k-1) if k else 0)
        check(len(links) == dim, 'sector dimension')
        total = 0
        for parity in [1, -1]:
            vectors = []
            for word in links:
                rev = reverse(word, n)
                if word > rev or (word == rev and parity == -1):
                    continue
                v = link_vector(word).copy()
                if word != rev:
                    for mask, value in link_vector(rev).items():
                        v[mask] = v.get(mask, 0) + parity * value
                vectors.append({s: x for s, x in v.items() if x})
            if vectors:
                split.append((k, parity, vectors))
            total += len(vectors)
        check(total == dim, 'parity dimensions')
    return split


def rotate(x, y):
    return -y, x+y


def lattice_key(a, b, kagome):
    """D6 images on the triangular lattice. Kagome omits (0,0) mod 2."""
    keys = []
    for p, q in [(a,b), (b,a)]:
        for _ in range(6):
            x, y = p
            u, v = q
            for s, t, dx, dy in [(x, y, u-x, v-y), (y, x, v-y, u-x)]:
                keys.append((s%2, t%2, dx, dy) if kagome else (dx, dy))
            p, q = rotate(*p), rotate(*q)
    return min(keys)


def kagome_points():
    pts = {}
    x, y = 1, 0
    for i, j in zip([0, 1, 2, 11, 10, 9], [3, 4, 5, 8, 7, 6]):
        pts[i] = x, y
        u, v = rotate(x, y)
        pts[j] = x+u, y+v
        x, y = u, v
    return pts


def pair_class(kind, n, i, j):
    """Classify identical couplings under physical lattice isometries."""
    if kind == 'chain':
        return (j-i,)
    if kind in ['square', 'cross']:
        if kind == 'cross':
            check(n == 12, 'cross size')
            pts = [p for p in range(16) if p not in [0,3,12,15]]
            i,j = pts[i],pts[j]
        w = {4:2, 6:3, 8:4, 10:5, 12:4}[n]
        return tuple(sorted((abs(i%w-j%w), j//w-i//w)))
    check(n == 12, 'cluster size')
    a, b = (i%4,i//4), (j%4,j//4)
    if kind == 'triangular':
        return lattice_key(a, b, False)
    if kind == 'kagome':
        pts = kagome_points()
        return lattice_key(pts[i], pts[j], True)
    if kind == 'honeycomb':
        # Brick wall with vertical bonds going up from even sites.
        dx, dy = b[0]-a[0], b[1]-a[1]
        if (dx,dy) == (1,0) or ((dx,dy) == (0,1) and sum(a)%2 == 0):
            return (0,)
        # Translation by parity-preserving displacements and central inversion.
        u, v = sum(a)%2, sum(b)%2
        return (1, min(u, 1-v), dx, dy)
    raise ValueError(kind)


@cache
def groups(kind, n, ratio):
    """Bond classes and total coefficients per physical lattice site."""
    required = {'chain': {(1,):Q(1), (2,):ratio},
                'square': {(0,1):Q(2), (1,1):2*ratio},
                'cross': {(0,1):Q(2), (1,1):2*ratio},
                'triangular': {lattice_key((0,0), (1,0), False):Q(3)},
                'kagome': {lattice_key((1,0), (0,1), True):Q(2)},
                'honeycomb': {(0,):Q(3,2)}}[kind]
    classes = {}
    for i, j in combinations(range(n), 2):
        key = pair_class(kind, n, i, j)
        classes.setdefault(key, []).append((i,j))
    check(required.keys() <= classes.keys(), 'missing physical bonds')
    return [(edges, required.get(key, Q(0))) for key, edges in sorted(classes.items())]


def rev_edge(edge, n):
    i, j = edge
    return n-1-j, n-1-i


@cache
def four_key(kind, edge):
    """Canonical unordered pair of disjoint unordered pairs modulo isometries."""
    check(kind in ('square','cross','kagome','triangular'), 'four-site geometry')
    if kind == 'kagome':
        points = kagome_points()
    else:
        ids = range(12) if kind != 'cross' else sorted(set(range(16))-{0,3,12,15})
        points = [(i%4,i//4) for i in ids]
    pos = [points[i] for i in edge]
    square = kind in ('square','cross')
    period = 2 if kind == 'kagome' else 1
    keys = []
    for _ in range(4 if square else 6):
        for pts in (pos, [(y,x) for x,y in pos]):
            x0,y0 = min(pts)
            pts0 = [(x-x0+x0%period, y-y0+y0%period) for x,y in pts]
            keys.append(tuple(sorted((tuple(sorted(pts0[:2])),tuple(sorted(pts0[2:]))))))
        pos = [(-y,x) if square else rotate(x,y) for x,y in pos]
    return min(keys)


def four_body(kind, n, terms):
    check(type(terms) is list, 'four-site list')
    swaps, net = {}, {}
    for term in terms:
        check(type(term) is list and len(term) == 5 and
              all(type(x) is int for x in term), 'four-site term')
        i,j,k,l,w = term
        edge = i,j,k,l
        check(n == 12 and 0 <= i < j < n and i < k < l < n and
              len(set(edge)) == 4 and w and edge not in swaps, 'four-site indices')
        key = four_key(kind, edge)
        net[key] = net.get(key, 0) + w
        swaps[edge] = w
    check(not any(net.values()), 'nonzero four-site transfer')
    for (i,j,k,l), w in swaps.items():
        a, b = sorted([rev_edge((i,j),n), rev_edge((k,l),n)])
        check(swaps.get(a+b) == w, 'four-site inversion')
    return swaps


def make_matrix(vectors, weights, offset, swaps):
    """Lower triangle of V^T [sum w_ij (2 SWAP_ij - I) + sum c SWAP SWAP - offset I] V."""
    index = {}
    for row, v in enumerate(vectors):
        for mask, x in v.items():
            index.setdefault(mask, []).append((row, x))
    ww = [(1 << i, 1 << j, w) for (i, j), w in weights.items() if w]
    zz = [(1 << i, 1 << j, 1 << k, 1 << l, w)
          for (i, j, k, l), w in swaps.items()]
    action = {}
    for s in index:
        diag = -offset
        terms = []
        for a, b, w in ww:
            if bool(s & a) == bool(s & b):
                diag += w
            else:
                diag -= w
                t = s ^ a ^ b
                if t in index:
                    terms.append((t, 2*w))
        for a,b,c,d,w in zz:
            t = s
            if bool(s & a) != bool(s & b):
                t ^= a | b
            if bool(s & c) != bool(s & d):
                t ^= c | d
            if t in index:
                terms.append((t,w))
        action[s] = terms + [(s, diag)]
    mat = []
    for row, v in enumerate(vectors):
        line = [0]*(row+1)
        y = {}
        for s, x in v.items():
            for t, a in action[s]:
                y[t] = y.get(t, 0) + x*a
        for t, b in y.items():
            if b:
                for col, a in index[t]:
                    if col > row:
                        break
                    line[col] += b*a
        mat.append(line)
    return mat


def factor(mat):
    """Exact positive LDL. Store d_j, the integer leading minors. The
    pivots are d_j / d_{j-1}, d_0=1, and L_ij is a_ij / d_j at stage j.
    """
    prev, minors = 1, []
    for k in range(len(mat)):
        d = mat[k][k]
        check(d > 0, f'nonpositive principal minor {k+1} of {len(mat)}')
        col = [0]*k + [r[k] for r in mat[k:]]
        for i in range(k+1, len(mat)):
            a = col[i]
            line = mat[i]
            for j in range(k+1, i+1):
                line[j], rem = divmod(d*line[j] - a*col[j], prev)
                if rem:
                    raise ValueError('inexact Bareiss division')
        minors.append(d)
        prev = d
    return minors


def operator(doc):
    kind, n, j2 = doc['geometry'], doc['sites'], doc['j2']
    check(kind in ['chain','square','cross','triangular','honeycomb','kagome'],
          'unknown geometry')
    check(type(n) is int and n in (4,6,8,10,12), 'site count')
    ratio = Q(j2)
    check(str(ratio) == j2 and 0 <= ratio <= 1, 'invalid J2')
    check(not ratio or kind in ('chain','square','cross'), 'unexpected J2')
    scale, e, w = doc['denominator'], doc['energy_numerator'], doc['weights']
    check(type(scale) is int and scale > 0 and type(e) is int, 'rational format')
    check(type(w) is list and len(w) == comb(n,2) and
          all(type(x) is int for x in w), 'bond coefficients')
    couplings = dict(zip(combinations(range(n), 2), w, strict=True))
    for edges, target in groups(kind, n, ratio):
        total = sum(couplings[edge] for edge in edges)
        check(Q(total, scale) == target, 'nonzero net transfer')
    for edge, value in couplings.items():
        check(couplings[rev_edge(edge, n)] == value, 'broken inversion')
    return couplings, 4*e, four_body(kind, n, doc['double_swaps'])


def reflection(kind, n, weights, swaps):
    """An optional second involution of the finite cluster."""
    if n != 12 or kind not in ('kagome','square','cross'):
        return None
    if kind == 'kagome':
        pts = kagome_points()
        lookup = {v:i for i,v in pts.items()}
        perm = tuple(lookup[pts[i][::-1]] for i in range(n))
    else:
        ids = list(range(12)) if kind == 'square' else sorted(set(range(16))-{0,3,12,15})
        perm = tuple(ids.index(i^3) for i in ids)
    check(all(perm[perm[i]] == i and perm[n-1-i] == n-1-perm[i]
              for i in range(n)), 'reflection must commute with inversion')
    def pair(i,j):
        return tuple(sorted((perm[i],perm[j])))
    for (i,j),w in weights.items():
        check(weights[pair(i,j)] == w, 'pair reflection')
    for (i,j,k,l),w in swaps.items():
        a,b = sorted([pair(i,j),pair(k,l)])
        check(swaps.get(a+b) == w, 'double-swap reflection')
    return perm


def choose_column(v, pivots):
    """Greedy selection modulo 3 using two bit sets. The final dimension
    and exact rational LDL independently ensure a basis was obtained.
    """
    x = sum(1<<i for i,a in v.items() if a%3 == 1)
    y = sum(1<<i for i,a in v.items() if a%3 == 2)
    while x or y:
        j = (x|y).bit_length()-1
        if y>>j:
            x,y = y,x
        if j not in pivots:
            pivots[j] = x,y
            return True
        b,a = pivots[j]  # add the negative pivot, with a and b its + and - bits
        u, z = ~(x|y), ~(a|b)
        x,y = (x&z)|(a&u)|(y&b), (y&z)|(b&u)|(x&a)
    return False


def reflect_split(vectors, perm):
    if perm is None:
        yield 0, vectors
        return
    masks = {s: sum(1<<j for i,j in enumerate(perm) if (s>>i)&1)
             for v in vectors for s in v}
    count = 0
    for sign in [1,-1]:
        subspace, pivots = [], {}
        for v in vectors:
            w = v.copy()
            for s,a in v.items():
                t = masks[s]
                w[t] = w.get(t,0) + sign*a
            if choose_column(w, pivots):
                subspace.append({s:a for s,a in w.items() if a})
        count += len(subspace)
        if subspace:
            yield sign, subspace
    check(count == len(vectors), 'reflection dimensions')


def proof(doc):
    weights, offset, swaps = operator(doc)
    perm = reflection(doc['geometry'], doc['sites'], weights, swaps)
    for k, sign, vectors in blocks(doc['sites']):
        for parity, v in reflect_split(vectors, perm):
            minors = factor(make_matrix(v, weights, offset, swaps))
            yield {'down':k, 'inversion':sign*(-1)**k,
                   'reflection':parity, 'minors':minors}


def compare_minor(actual, claimed):
    check(type(claimed) is int and actual == claimed and claimed > 0, 'pivot')


def compare_blocks(actual, claimed):
    check(type(claimed) is list and len(actual) == len(claimed), 'block count')
    for a, b in zip(actual, claimed, strict=True):
        check(type(b) is dict and a.keys() == b.keys(), 'block fields')
        for key in ['down', 'inversion', 'reflection']:
            check(type(b[key]) is int and b[key] == a[key], 'block label')
        check(type(b['minors']) is list and len(a['minors']) == len(b['minors']),
              'pivot count')
        for d, claimed_d in zip(a['minors'], b['minors'], strict=True):
            compare_minor(d, claimed_d)


def encode(doc):
    return (json.dumps(doc, sort_keys=True, indent=2, allow_nan=False)+'\n').encode()


def decode(data, expected):
    check(sha256(data).hexdigest() == expected, 'unrecognized artifact')
    doc = json.loads(data)
    check(encode(doc) == data, 'noncanonical encoding')
    check(set(doc) == {'geometry','sites','j2','denominator',
                       'energy_numerator','weights','double_swaps','ldl'}, 'certificate schema')
    return doc


def reject(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return 1
    raise RuntimeError('accepted mutated energy certificate')


def match(actual, expected):
    check(actual == expected, 'mismatch')


def perturb(node):
    for key in (node if type(node) is dict else range(len(node))):
        value = node[key]
        if isinstance(value, (dict,list)):
            yield from perturb(value)
        else:
            node[key] = value+1 if type(value) is int else value+'!'
            yield None
            node[key] = value


def mutations_for(doc, blocks_actual, digest):
    """Exercise the integrity check and the arithmetic tests separately."""
    raw = encode(doc)
    errors = 0
    for bad in [raw+b' ', raw[:-1], b'{}', b'null', b'{"x":0,"x":1}']:
        errors += reject(decode, bad, digest)
    # Each scalar in the canonical document is individually changed.
    trial = json.loads(raw)
    for _ in perturb(trial):
        errors += reject(match, trial, doc)
    match(trial, doc)
    # Check every independently recomputed Bareiss minor against a false one.
    for block in blocks_actual:
        for d in block['minors']:
            errors += reject(compare_minor, d, d+1)
    errors += reject(compare_blocks, blocks_actual, trial['ldl'][1:])
    for field in ('down','inversion','reflection'):
        trial['ldl'][0][field] += 1
        errors += reject(compare_blocks, blocks_actual, trial['ldl'])
        trial['ldl'][0][field] -= 1
    # Break each bond sum, each product-of-swaps sum and the scale.
    for i in range(len(trial['weights'])):
        trial['weights'][i] += 1
        errors += reject(operator, trial)
        trial['weights'][i] -= 1
    for term in trial['double_swaps']:
        term[4] += 1
        errors += reject(operator, trial)
        term[4] -= 1
    for value in (0, -1, True, trial['denominator']+1):
        errors += reject(operator, {**trial, 'denominator':value})
    ratio = '1' if doc['j2'] != '1' else '0'
    errors += reject(operator, {**trial, 'j2':ratio})
    # A change of the proposed lower bound must change the first pivot.
    proposal = {**trial, 'energy_numerator':trial['energy_numerator']+1}
    first = next(proof(proposal))['minors'][0]
    errors += reject(compare_minor, first, trial['ldl'][0]['minors'][0])
    # An impossible claim fails positivity already on the polarized vector.
    errors += reject(next, proof({**trial,'energy_numerator':10*trial['denominator']}))
    match(trial, doc)
    return errors


def verify(mutations=False):
    base = Path(__file__).resolve().parent/'certificates'/'quantum'
    check({p.name for p in base.glob('energy*.json')} == set(MANIFEST), 'file list')
    rows, count = [], 0
    for name,digest in MANIFEST.items():
        doc = decode((base/name).read_bytes(), digest)
        actual = list(proof(doc))
        compare_blocks(actual, doc['ldl'])
        if mutations:
            count += mutations_for(doc, actual, digest)
        label = '{} n={} J2={}'.format(doc['geometry'],doc['sites'],doc['j2'])
        lb = Q(doc['energy_numerator'],doc['denominator'])
        rows.append(dict(kind='energy',case=label,quantity='energy_per_site_lb',value=str(lb)))
    if mutations:
        for mat in ([[0]], [[-1]], [[1], [1,1]], [[1], [2,1]]):
            count += reject(factor, mat)
        count += reject(compare_minor, 1, True)
        print(f'energy mutations rejected: {count}')
    return rows


# Pins identify the selected candidates even if a change would still be a
# valid theorem. No digest serves as a positivity or zero-sum proof.
MANIFEST = {
    'energy_chain_10_j0.json': '8dae9e6ccd51313351f91868e643b436a821494c01beedd2d2294bf24f148cd7',
    'energy_chain_10_j1-10.json': 'b55e2337c4152db441f92f4e4e941bcbb1255a562a3bb4444c8740acfaf08bfb',
    'energy_chain_10_j1-2.json': 'bc3514a144705f4c42636072bff85317973eae426f455dbfa2047903841e508f',
    'energy_chain_10_j1-4.json': 'dd343104d406c40288c99b5ab6fcf1810421bcc36152eaf972d78774ca6b89c7',
    'energy_chain_10_j1-5.json': 'f5af3ab09885a96e9c9301023073bd375c0625f833008c6e19afee6f6983d5cb',
    'energy_chain_10_j1-8.json': '0f2ccfa5d12e5ede8064cbcdb233e4e40c52fd90565faf43c70f0ff7a7e9e11a',
    'energy_chain_10_j1.json': '9d7db54a5ddc0815a40ef9bb6bb2b2df224d876c3171bb67df88a5a154036c3a',
    'energy_chain_10_j2-5.json': 'ab797bf681cb1c94a971bd28a888e89e2358100f689d0a0c115508c399e48534',
    'energy_chain_10_j3-10.json': '55da00d6ad49c085ce4b2cc55018eb55465bb2bd91130852ab671ea2d0fb0fb6',
    'energy_chain_10_j3-4.json': '5a55bbfeefe2f39c7f5e2bbd9957c005e937bf57743440a90e9b7da09702ab69',
    'energy_chain_10_j3-5.json': '28106ff26b12dd65a90d2ddf8d0b8f3d7fb9f7ee255a176c9459d45b28e9ddb6',
    'energy_chain_10_j3-8.json': 'd5d65b3dce8dad700666a838da32facbf0fb9c0385d5753eb679bc6631c34a33',
    'energy_chain_10_j4-5.json': '4c8a3e146fb2552bf5df7960d840790df3becfd747c40911dfb52a43ac413f22',
    'energy_chain_10_j5-8.json': 'f91b45faafe2a793c58fe4a24897f4ad23ae2d8c8a1cd6b31042dc83f43a977d',
    'energy_chain_10_j7-10.json': '38bf0634a4579e3580896ad64578a58c07fb08dbca297bb2e48bb05af502c403',
    'energy_chain_10_j7-8.json': '2b4cb18013640719c155e56f431bb568f5b2d992e82f4403fad25aaa48db5f7c',
    'energy_chain_10_j9-10.json': 'a8983df23f9d9d9a720b2b3525076e6c4ac16de219d87b2c3399ca8409d5c797',
    'energy_chain_12_j0.json': '0c2663a2f835c8c6bc7875d6043368ecd6a4bdc53cae4bb1c4f1cb8f7937620d',
    'energy_chain_4_j0.json': '38d422f6c43b18d9d5ac752fcdb4dbc600a8feeaac69aab3ce3cff59bbebd826',
    'energy_chain_6_j0.json': '9d199653016a58274568a6f0d10984ff53cd3fd0d56dab054c2c82e1ff1d1e8e',
    'energy_chain_8_j0.json': 'd76cfa76a47abc7b444a75210f69780a80d5c4c2f6722a3cf8757ac0c977f0be',
    'energy_cross_12_j0.json': '3bacf4d73b518bd1a93716e75a106b1fe52070324ad34c9c6d0b02829fd62609',
    'energy_honeycomb_12_j0.json': 'fb49afc141befddd157a527459abb4dc879b73e8f94d07be23fe47fa12f1b704',
    'energy_kagome_12_j0.json': '0ab889dbeac4f3fc0630feae6c259794e62631f3d7a3f979a29cf3224ba697a9',
    'energy_square_10_j0.json': 'e0a882b21b005ab2e6833652fe077ad959facec9b3f0249f881b28e7f67a2edb',
    'energy_square_10_j1-2.json': 'a2504073128fdf446190fa55ae5c8814f0221d624d1e70d43940545e9f593cbc',
    'energy_square_12_j1-2.json': '97951250d535cf65b6214417cc1506647dda853ee9be2b5f4f127d26417b1c78',
    'energy_square_4_j0.json': '36ea1b5e8717e5c8be3d650acf964c731224dc4c5b5e67c055bce1b7040d0167',
    'energy_square_4_j1-2.json': '9f805dfdffba025a5388f19dc07c06d9a560ca98b6759428e3b283bd34c898ec',
    'energy_square_6_j0.json': '3093a533a5326dcbc6e6ba98bad3b53798ac5ee4e7463b982c64118ceae86420',
    'energy_square_6_j1-2.json': '92531bc4b089536262ee97a930227fca860de2ae7ed6be5fb04fa2052edee8f9',
    'energy_square_8_j0.json': '0be8ca5b63d0091638dd317e5c863aeb4b8e3398b6ca56b3f8e7f5dabed3043c',
    'energy_square_8_j1-2.json': '54c5dd97b022872ffa49453cbf418b61d638cddb4b072a9614b9d96e65acf8c7',
    'energy_triangular_12_j0.json': 'bf7e12dd5268325c83c5b6ffed23d27b7168746052bb2d65b4b0c43e7856974e',
}


if __name__ == '__main__':
    for row in verify(mutations=True):
        print(row)
