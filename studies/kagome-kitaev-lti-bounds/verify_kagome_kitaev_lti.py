#!/usr/bin/env python3
"""Exact proof replay for the Kagome and honeycomb enclosures. Requires Python >= 3.10, standard library only."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import product, combinations
import json
from math import isqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent.joinpath("certificates")
D = 10**7
KG, KH = "kagome", "kh"
BASE = {KG: ((1, 0), (0, 1), (1, 1)), KH: ((1, 0), (-1, 0))}
AXES = ((1, 0), (0, -1), (-1, 1))
JOBS = ([(KG, Q(1), Q(k, 20)) for k in (-2, 0, 1, 2, 3, 4, 5)]
        + [(KH, Q(1), Q(k)) for k in (-16, -8, -4, -3, -2, -1, 0, 2, 4, 8, 16)]
        + [(KH, Q(0), Q(k)) for k in (-1, 1)])


def require(test, message):
    if not test:
        raise ValueError(message)


require(sys.version_info >= (3, 10), "requires Python >= 3.10")


def filename(job):
    lat, j, k = job
    return f"{lat}_{j}_{k.numerator}_{k.denominator}.json"


def shift(lat, i, j):
    return (2*i, 2*j) if lat == KG else (i-j, i+2*j)


def cell(lat, p):
    x, y = p
    if lat == KG:
        return x//2, y//2, BASE[KG].index((x % 2, y % 2))
    require((x-y) % 3 != 0, "missing honeycomb site")
    b = (x-y) % 3 - 1
    u = x - BASE[KH][b][0]
    return (2*u+y)//3, (y-u)//3, b


def sq(p):
    x, y = p
    return x*x + y*y + x*y


def add(p, q):
    return p[0] + q[0], p[1] + q[1]


def neg(p):
    return -p[0], -p[1]


def edges(lat, p):
    """An orientation for each physical link with first site p."""
    if lat == KG:
        for k, shell in enumerate((((1, 0), (0, 1), (-1, 1)), ((1, 1), (-1, 2), (-2, 1)))):
            for v in shell:
                q = add(p, v)
                if q[0] % 2 or q[1] % 2:
                    yield q, k
    elif (p[0]-p[1]) % 3 == 1:
        for a, v in enumerate(AXES):
            yield add(p, v), a


def action(g, p):
    x, y = p
    if g >= 6:
        x, y = y, x
    for _ in range(g % 6):
        x, y = -y, x+y
    return x, y


def axis(g, a):
    u = action(g, AXES[a])
    return AXES.index(u if u in AXES else neg(u))


def patch(name):
    if name == "edge":
        return ((1, 0), (0, 1))
    ring = {action(i, (1, 0)) for i in range(6)}
    if name == "halo":
        return tuple(sorted(ring | {add(p, p) for p in ring}))
    if name == "star":
        return tuple(sorted(ring | {action(i, (1, 1)) for i in range(6)}))
    offset = (2, 0) if name == "bow" else (1, 1)
    return tuple(sorted(ring | {add(p, offset) for p in ring}))


def names(job):
    if job[0] == KG:
        return ("star", "bow")
    if job[1:] == (1, 0):
        return ("halo",)
    return ("edge",) if job[1:] == (1, -2) else ("pair",)


def sym(name):
    s = patch(name)
    d = {"halo": (0, 0), "star": (0, 0), "bow": (2, 0), "pair": (1, 1), "edge": (1, 1)}[name]
    inv = tuple(s.index(add(d, neg(p))) for p in s)
    out = [tuple(range(len(s))), inv]
    if name in ("star", "bow", "halo"):
        mirror = tuple(s.index((x+y, -y)) for x, y in s)
        out.extend([mirror, tuple(inv[i] for i in mirror)])
    return tuple(out)


def image(lat, term, perm, axes=(0, 1, 2)):
    if lat == KG:
        return tuple(sorted(tuple(sorted((perm[i], perm[j]))) for i, j in term))
    return tuple(sorted((perm[i], axes[a]) for i, a in term))


@lru_cache(maxsize=16384)
def orbit(lat, term, *, matching=False):
    """Canonical representative modulo cell translations and all 12 orientations."""
    vertices = {i for i, j in term}
    kind = KG if matching else lat
    if kind == KG:
        vertices.update(j for i, j in term)
    codes = []
    for g in range(12):
        coords = {p: cell(lat, action(g, p)) for p in vertices}
        u = min(t[0] for t in coords.values())
        v = min(t[1] for t in coords.values())
        loc = {p: (i-u, j-v, b) for p, (i, j, b) in coords.items()}
        codes.append(image(kind, term, loc, tuple(axis(g, a) for a in range(3))))
    return min(codes)


def bits(n, kg):
    if kg:
        return sorted(sum(1 << k for k in t) for t in combinations(range(n), n//2))
    return range(1 << n)


@lru_cache(None)
def sectors(name):
    """Character orbits in the relevant computational basis."""
    isotropic = name in ("bow", "star", "halo")
    group = sym(name)
    n = len(group[0])
    for i, p in enumerate(group):
        require(sorted(p) == list(range(n)), "symmetry permutation")
        for j, q in enumerate(group):
            require(tuple(p[k] for k in q) == group[i ^ j], "group law")
    full = (1 << n)-1
    has_flip = n % 2 == 0
    states = bits(n, isotropic)
    unused = set(states)
    rows = []
    for z in states:
        if z not in unused:
            continue
        values = tuple(sum(((z >> i) & 1) << j for i, j in enumerate(p)) for p in group)
        if has_flip:
            values += tuple(full ^ u for u in values)
        unused.difference_update(values)
        rows.append(values)
    out = []
    for parity in range(1 if isotropic else 2):
        for ch in range(len(group) * (1 + int(has_flip))):
            lookup, reps, norms = {}, [], []
            for row in rows:
                if not isotropic and row[0].bit_count() % 2 != parity:
                    continue
                if any(t == row[0] and (ch & k).bit_count() % 2 for k, t in enumerate(row)):
                    continue
                reps.append(row[0])
                norms.append(len(set(row)))
                for k, t in enumerate(row):
                    lookup[t] = len(reps) * (1 - 2*((ch & k).bit_count() % 2))
            if reps:
                out.append((lookup, reps, norms))
    require(sum(len(x[1]) for x in out) == len(states), "incomplete sector decomposition")
    return out


def masks(lat, term):
    if lat == KG:
        return tuple((1 << i) + (1 << j) for i, j in term)
    return (sum(1 << i for i, a in term if a != 2),
            sum(1 << i for i, a in term if a != 0),
            1 - sum(a == 1 for i, a in term) % 4)


def blocks(lat, name, table, floor):
    """Integer quadratic forms in unnormalized signed orbit sums."""
    ops = [(masks(lat, t), w) for t, w in table.items()]
    for lookup, reps, norms in sectors(name):
        matrix = []
        for i, z in enumerate(reps):
            row = [0]*len(reps)
            row[i] = -floor
            if lat == KG:
                for pairs, w in ops:
                    u = z
                    for m in pairs:
                        if 0 < (z & m) < m:
                            u ^= m
                    j = lookup.get(u, 0)
                    if j:
                        row[abs(j)-1] += w if j > 0 else -w
            else:
                for (flip, phase, sign), w in ops:
                    j = lookup.get(z ^ flip, 0)
                    if j:
                        row[abs(j)-1] += sign*w*(1-2*((phase & z).bit_count() % 2))*(1 if j > 0 else -1)
            matrix.append([x*norms[i] for x in row])
        yield matrix


def record(matrix):
    h = sha256()
    for row in matrix:
        h.update((",".join(map(str, row))+"\n").encode("ascii"))
    return {"order": len(matrix), "sha256": h.hexdigest()}


def bareiss(matrix):
    """Symmetric fraction-free elimination, with exact zero-row handling."""
    n = len(matrix)
    require(n > 0 and all(len(row) == n for row in matrix), "square matrix")
    for i, row in enumerate(matrix):
        require(all(type(x) is int for x in row) and
                all(row[j] == matrix[j][i] for j in range(i)), "symmetric integer matrix")
    a = [list(r) for r in matrix]
    previous = 1
    rank = 0
    for i, row in enumerate(a):
        pivot = row[i]
        if not pivot:
            require(not any(row[i+1:]), "nonzero row at zero pivot")
            continue
        require(pivot > 0, "negative Bareiss pivot")
        for j in range(i+1, n):
            r, x = a[j], row[j]
            for k in range(j, n):
                r[k], rem = divmod(pivot*r[k] - x*row[k], previous)
                require(rem == 0, "inexact Bareiss step")
        previous = pivot
        rank += 1
    return rank


def unique(pairs):
    data = {}
    for k, x in pairs:
        require(k not in data, "duplicate JSON key")
        data[k] = x
    return data


def reject_number(token):
    raise ValueError("noninteger JSON token")


def loads(raw):
    try:
        data = json.loads(raw, object_pairs_hook=unique, parse_float=reject_number,
                          parse_constant=reject_number)
    except RecursionError:
        raise ValueError("JSON nesting too deep") from None
    # Some decoders tolerate tens of thousands of nested containers.
    level = [data]
    for _ in range(32):
        children = []
        for node in level:
            if type(node) is dict:
                children.extend(node.values())
            elif type(node) is list:
                children.extend(node)
        if not children:
            return data
        level = children
    raise ValueError("JSON nesting too deep")


def fields(d, names):
    require(type(d) is dict and set(d) == set(names.split()), "fields "+names)


def array(a, n):
    require(type(a) is list and len(a) == n, "array length")


def ints(a, n):
    array(a, n)
    require(all(type(x) is int for x in a), "integer required")
    return tuple(a)


def coords(a, n):
    array(a, n)
    return tuple(ints(p, 2) for p in a)


def frac(a):
    x, y = ints(a, 2)
    require(y > 0, "nonpositive denominator")
    q = Q(x, y)
    require(q.denominator == y, "unreduced fraction")
    return q


def check_isotropic(table):
    """Test membership in the span of dot products and disjoint products thereof."""
    for ids in {tuple(i for i, a in term) for term in table}:
        def coefficient(axes):
            return table.get(tuple(zip(ids, axes, strict=True)), 0)

        if len(ids) == 2:
            require(coefficient((0, 0)) == coefficient((1, 1)) == coefficient((2, 2)),
                    "anisotropic exchange")
        else:
            # The three independent contractions are distinguished by xxyy, xyxy, xyyx.
            weights = [coefficient(tuple(int(i not in (0, j)) for i in range(4))) for j in (1, 2, 3)]
            for axes in product(range(3), repeat=4):
                target = 0
                for j, w in enumerate(weights, 1):
                    k, h = [i for i in (1, 2, 3) if i != j]
                    if axes[0] == axes[j] and axes[k] == axes[h]:
                        target += w
                require(coefficient(axes) == target, "anisotropic contraction")


def parse(lat, name, raw):
    fields(raw, "name sites floor terms blocks")
    sites = patch(name)
    n = len(sites)
    require(raw["name"] == name and coords(raw["sites"], n) == sites, "patch geometry")
    require(type(raw["floor"]) is int, "integer patch floor")
    array(raw["blocks"], len(sectors(name)))
    for b in raw["blocks"]:
        fields(b, "order sha256")
        require(type(b["order"]) is int and b["order"] > 0 and
                type(b["sha256"]) is str and len(b["sha256"]) == 64, "block descriptor")
    terms = raw["terms"]
    require(type(terms) is list and 0 < len(terms) <= 5000, "terms")
    table = {}
    group = sym(name)
    for item in terms:
        array(item, 2)
        c, word = item
        require(type(c) is int and c != 0, "integer coefficient")
        require(type(word) is list and len(word) in ((1, 2) if lat == KG else (2, 4)), "length")
        t = coords(word, len(word))
        if lat == KG:
            ids = [k for edge in t for k in edge]
        else:
            ids = [i for i, a in t]
            axes = [a for i, a in t]
            require(all(0 <= a < 3 and axes.count(a) % 2 == 0 for a in axes), "Pauli axes")
        require(len(set(ids)) == len(ids) and min(ids) >= 0 and max(ids) < n, "site indices")
        images = {image(lat, t, g) for g in group}
        require(t == min(images) and t not in table, "noncanonical or repeated orbit")
        table.update(dict.fromkeys(images, c))
    if name == "halo":
        check_isotropic(table)
    return name, table, raw["floor"]


def plane(job, parts, offset):
    lat, j, k = job
    counts = Counter()
    for name, table, _ in parts:
        s = patch(name)
        for t, c in table.items():
            counts[orbit(lat, image(lat, t, s))] += c
    expected = Counter()
    for p in BASE[lat]:
        for q, link in edges(lat, p):
            if lat == KG:
                expected[orbit(lat, ((p, q),))] += Q(D, 6)*(j, k)[link]
            else:
                for a in range(3):
                    expected[orbit(lat, ((p, a), (q, a)))] += Q(D, 8)*(j+k*(a == link))
    require(counts == expected, "infinite plane identity")
    require(offset == (-Q(D, 2)*(j+k) if lat == KG else 0), "identity coefficient")
    return len(counts)


def periodic(job, parts, offset, side):
    """Translate actual oriented terms. Target built by torus distance enumeration."""
    lat, j, k = job
    basis = BASE[lat]
    n = len(basis)
    require(side in (6, 8), "torus side")
    cells = list(product(range(side), repeat=2))

    def label(i, h, b):
        return ((i % side)*side+h % side)*n + b

    def code(p):
        return label(*cell(lat, p))

    positions = [add(shift(lat, x, y), p) for x, y in cells for p in basis]
    orient = Counter()
    for name, table, _ in parts:
        for g in range(12):
            loc = tuple(code(action(g, p)) for p in patch(name))
            require(len(set(loc)) == len(loc), "patch collision")
            spin = tuple(axis(g, a) for a in range(3))
            for t, c in table.items():
                orient[image(lat, t, loc, spin)] += n*c
    got = Counter()
    active = [(t, c) for t, c in orient.items() if c]
    for u, w in cells:
        move = [label(x+u, y+w, b) for x, y in cells for b in range(n)]
        for t, c in active:
            got[image(lat, t, move)] += c
    want = Counter()
    for i, p in enumerate(positions):
        for d in product(range(-2, 3), repeat=2):
            r = sq(d)
            if r != 1 and (lat == KH or r != 3):
                continue
            q = add(p, d)
            if (lat == KH and (q[0]-q[1]) % 3 == 0) or (lat == KG and not (q[0] % 2 or q[1] % 2)):
                continue
            h = code(q)
            if h <= i:
                continue
            if lat == KG:
                want[((i, h),)] += 6*D*(j if r == 1 else k)
            else:
                for a, v in enumerate(AXES):
                    want[((i, a), (h, a))] += 3*D*(j+k*(d in (v, neg(v))))
    require(len(want) == (12 if lat == KG else 9)*side*side, "torus count")
    require(got == want, "torus coefficient")
    require(12*len(positions)*offset == (-Q(1, 2)*sum(want.values()) if lat == KG else 0),
            "torus identity")


def tile_line(lat, tile):
    fields(tile, "period sites parity amplitudes")
    lx, ly = ints(tile["period"], 2)
    n = len(BASE[lat])*lx*ly
    require(lx > 0 and ly > 0 and 2 <= n <= 18 and n % 2 == 0, "tile periods")
    sites = coords(tile["sites"], n)
    residues = set()
    for x, y in sites:
        require(lat != KG or x % 2 or y % 2, "outside lattice")
        i, h, b = cell(lat, (x, y))
        residues.add((i % lx, h % ly, b))
    require(len(residues) == n, "tile must be a transversal")
    parity = tile["parity"]
    require(type(parity) is int and parity in (0, 1), "weight parity")
    if lat == KG:
        require(parity == n//2 % 2, "half filling")
        states = bits(n, True)
        a = ints(tile["amplitudes"], len(states)//2)
        psi = dict(zip(states, a+tuple((-1)**parity*c for c in reversed(a)), strict=True))
    else:
        a = ints(tile["amplitudes"], 1 << (n-1))
        psi = {(z << 1) | ((z.bit_count()+parity) % 2): c for z, c in enumerate(a)}
    norm = sum(c*c for c in psi.values())
    require(norm > 0, "zero state")
    moment = [sum(c*c*(1-2*((z >> i) & 1)) for z, c in psi.items()) for i in range(n)]
    rows = {cell(lat, p): i for i, p in enumerate(sites)}
    reps = {(x % lx, y % ly, b): i for (x, y, b), i in rows.items()}
    numer = [0, 0]
    for i, p in enumerate(sites):
        for q, link in edges(lat, p):
            x, y, b = cell(lat, q)
            j = reps[x % lx, y % ly, b]
            if sites[j] == q:
                mask = (1 << i) | (1 << j)
                xx, yy, zz = 0, 0, 0
                for z, c in psi.items():
                    sign = 1 if (z & mask) in (0, mask) else -1
                    t = c*psi.get(z ^ mask, 0)
                    xx += t
                    yy -= sign*t
                    zz += sign*c*c
                xyz = (xx*norm, yy*norm, zz*norm)
            else:
                xyz = (0, 0, moment[i]*moment[j])
            if lat == KG:
                numer[link] += sum(xyz)
            else:
                numer[0] += sum(xyz)
                numer[1] += xyz[link]
    return tuple(Q(a, 4*n*norm*norm) for a in numer)


def ceil(x, y):
    return -((-x)//y)


@lru_cache(None)
def kitaev():
    """Directed fixed-point enclosure of -mean |1+exp(iu)+exp(iv)| / 8."""
    scale = 10**40
    root = isqrt(3*scale*scale)
    nterms = 100000

    def atan(d):
        # 100 terms, next term positive.
        lo = hi = 0
        for h in range(100):
            den = (2*h+1)*d**(2*h+1)
            num = scale*(-1)**h
            lo += num//den
            hi += ceil(num, den)
        return lo, hi+ceil(scale, 201*d**201)

    a, b = atan(5)
    c, d = atan(239)
    pi_l, pi_h = 16*a-4*d, 16*b-4*c
    # N_1 = atanh(1/sqrt(3)). Bound the remaining geometric series.
    nl = nh = 0
    for i in range(100):
        den = (2*i+1)*3**(i+1)
        nl += root//den
        nh += ceil(root+1, den)
    nh += ceil(root+1, 2*3**100)
    # M_n = integral from pi/3 to pi/2 of (2 cos t)^(2n), backwards.
    ml, mh = 0, scale
    moments = []
    for n in range(nterms, 0, -1):
        moments.append((ml, mh))
        ml = (2*n*ml+root)//(8*n-4)
        mh = ceil(2*n*mh+root+1, 8*n-4)
    require(6*ml <= pi_h and 6*mh >= pi_l, "M0 recurrence")
    sl, sh = root + pi_l//6, root+1+ceil(pi_h, 6)
    cl = ch = scale
    for n in range(1, nterms+1):
        if n > 1:
            nl = (root+(2*n-3)*nl)//(8*n-8)
            nh = ceil(root+1+(2*n-3)*nh, 8*n-8)
        cl = (cl*(2*n-3)**2)//(4*n*n)
        ch = ceil(ch*(2*n-3)**2, 4*n*n)
        ml, mh = moments.pop()
        sl += (cl*(ml+nl))//scale
        sh += ceil(ch*(mh+nh), scale)
    sh += ceil(scale, 4*nterms**3)
    low, high = Q(-sh, 4*pi_l), Q(-sl, 4*pi_h)
    require(low <= high and high-low < Q(1, 10**15), "Kitaev integral precision")
    return low, high


def verify(obj, job, tori=False):
    require(job in JOBS, "unknown target")
    lat, j, k = job
    fields(obj, "model exchange scale constant lower upper patches tile")
    require(obj["model"] == lat, "lattice")
    labels = "J1 J2" if lat == KG else "J K"
    fields(obj["exchange"], labels)
    require(tuple(frac(obj["exchange"][s]) for s in labels.split()) == (j, k), "exchange")
    require(type(obj["scale"]) is int and obj["scale"] == D and type(obj["constant"]) is int,
            "integer normalization")
    low, high = frac(obj["lower"]), frac(obj["upper"])
    specs = names(job)
    array(obj["patches"], len(specs))
    parts = [parse(lat, name, p) for name, p in zip(specs, obj["patches"], strict=True)]
    offset = obj["constant"]
    require(low*D == offset+sum(p[-1] for p in parts), "lower normalization")
    require(low <= high, "reversed interval")
    if job == (KH, 1, -2):
        require(low == high == Q(-3, 8), "Klein equality")
    if not j:
        left, right = kitaev()
        require(low <= left <= right <= high, "Kitaev integral comparison")
    count = plane(job, parts, offset)
    a, b = tile_line(lat, obj["tile"])
    require(a*j+b*k == high, "tile expectation")
    if tori:
        for side in (6, 8):
            periodic(job, parts, offset, side)
    sizes = []
    rank = 0
    for part, raw in zip(parts, obj["patches"], strict=True):
        for m, digest in zip(blocks(lat, *part), raw["blocks"], strict=True):
            require(record(m) == digest, "block commitment")
            rank += bareiss(m)
            sizes.append(len(m))
    return low, high, count, len(sizes), rank, sum(sizes)


def read(job):
    return loads(ROOT.joinpath(filename(job)).read_bytes())


def run(args):
    job, tori = args
    return verify(read(job), job, tori)


def roster():
    require({f.name for f in ROOT.iterdir()} == set(map(filename, JOBS)), "file roster")


def main():
    import multiprocessing
    parser = argparse.ArgumentParser()
    parser.add_argument("--torus-check", action="store_true")
    parser.add_argument("--jobs", type=int, choices=range(1, 9), default=5)
    args = parser.parse_args()
    roster()
    work = [(job, args.torus_check) for job in JOBS]
    if args.jobs == 1:
        results = list(map(run, work))
    else:
        with multiprocessing.get_context("fork").Pool(args.jobs) as pool:
            results = pool.map(run, work, chunksize=1)
    print("Exact lower and upper bounds per spin")
    if args.torus_check:
        print("Plane + 6x6 and 8x8 primitive-cell tori")
    for job, (low, high, classes, count, rank, dim) in zip(JOBS, results, strict=True):
        print(f"PASS {filename(job)} [{low}, {high}] classes={classes} blocks={count} rank={rank}/{dim}")
    lo, hi = kitaev()
    order = 10**16
    print(f"PASS pure Kitaev both signs [{(lo*order)//1}, {ceil(hi.numerator*order,hi.denominator)}] / {order}")
    print(f"PASS {len(results)} certificates, {sum(r[3] for r in results)} PSD blocks by exact Bareiss")


if __name__ == "__main__":
    main()
