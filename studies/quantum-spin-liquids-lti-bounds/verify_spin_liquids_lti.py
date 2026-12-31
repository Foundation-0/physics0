#!/usr/bin/env python3
"""Independent integer checks for the two periodic spin systems."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
import json
from operator import mul
from pathlib import Path

ROOT = Path(__file__).resolve().parent / "certificates"
GRID = {
    "ss": [(1, 2), (27, 40), (7, 10), (3, 4), (39, 50), (4, 5), (17, 20), (1, 1)],
    "tri": [(0, 1), (3, 50), (1, 10), (1, 8), (3, 20), (1, 5)],
}
STEPS = {
    "ss": ((1, 0), (0, 1)),
    "tri": ((1, 0), (0, 1), (1, -1), (1, 1), (2, -1), (1, -2)),
}


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def is_int(x):
    return type(x) is int


def bonds(lattice, x, y):
    """One copy per physical bond. SS diagonals indexed by square bottom left."""
    for k, (u, v) in enumerate(STEPS[lattice]):
        yield (x, y), (x+u, y+v), int(k >= 3)
    if lattice == "ss" and (x-y) % 2 == 0:
        r = x % 2
        yield (x+r, y), (x+1-r, y+1), 1


def patch(lattice, kind=0):
    if kind == 1:
        return tuple((x,y) for x in range(1,5) for y in range(4)
                     if x in (2,3) or y in (1,2))
    if lattice == "ss":
        return tuple((x, y) for x in range(4) for y in range(4)
                     if (x, y) not in ((0, 3), (3, 0)))
    return tuple(sorted([(0,0),(1,0),(0,1),(1,-1),(-1,1),(0,-1),(1,1),(2,-1),
                         (-1,0),(2,0),(-1,2),(0,2),(1,-2),(2,-2)]))


def move(lattice, k, v):
    """Space group modulo primitive translations. SS rotation about (1/2,3/2)."""
    x, y = v
    if lattice == "ss":
        if k >= 4:
            x, y = y, x
        for _ in range(k % 4):
            x, y = 2-y, x+1
    else:
        if k >= 6:
            x, y = y, x
        for _ in range(k % 6):
            x, y = -y, x+y
    return x, y


def spatial(lattice, sites):
    if len(sites) == 12:
        return tuple(range(12)), tuple(sites.index((5-x,3-y)) for x,y in sites)
    def images(x, y):
        if lattice == "ss":
            return (x,y), (y,x), (3-y,3-x), (3-x,3-y)
        return (x,y), (x+y,-y), (1-x-y,y), (1-x,-y)
    return tuple(tuple(sites.index(p) for p in row) for row in zip(*(images(*p) for p in sites)))


def canon(pairs):
    return tuple(sorted(tuple(sorted(edge)) for edge in pairs))


def image_term(term, perm):
    return canon((perm[i], perm[j]) for i, j in term)


def orbit(lattice, coords):
    """Canonical matching under plane space group, retaining SS sublattices."""
    period = 2 if lattice == "ss" else 1
    forms = []
    for k in range(8 if lattice == "ss" else 12):
        p = [[move(lattice, k, v) for v in edge] for edge in coords]
        a, b = (min(t[j] for e in p for t in e) // period * period for j in (0,1))
        forms.append(canon(((x-a,y-b) for x,y in e) for e in p))
    return min(forms)


def masks(n):
    return sorted(sum(1 << i for i in s) for s in combinations(range(n), n//2))


def moved(z, perm):
    return sum(((z >> i) & 1) << j for i, j in enumerate(perm))


@lru_cache(maxsize=4)
def sectors(perms):
    n = len(perms[0])
    full = (1 << n) - 1
    remaining = set(masks(n))
    orbits = []
    while remaining:
        z = min(remaining)
        images = tuple(moved(z, p) for p in perms)
        images += tuple(full ^ v for v in images)
        remaining.difference_update(images)
        orbits.append(images)
    out = []
    for ch in range(2*len(perms)):
        indices, reps, sizes = {}, [], []
        signs = [(-1)**((ch & k).bit_count()) for k in range(2*len(perms))]
        for images in orbits:
            if any(s < 0 and v == images[0] for v, s in zip(images, signs)):
                continue
            for v, s in zip(images, signs):
                indices[v] = s * (len(reps)+1)
            reps.append(images[0])
            sizes.append(len(set(images)))
        out.append((indices, reps, sizes))
    require(sum(len(r) for _, r, _ in out) == len(masks(n)), "character dimensions")
    return out


def unique_fields(pairs):
    result = {}
    for k, v in pairs:
        require(k not in result, "duplicate field")
        result[k] = v
    return result


def reject_number(s):
    raise ValueError("nonintegral JSON number")


def loads(raw):
    try:
        return json.loads(raw, object_pairs_hook=unique_fields, parse_float=reject_number,
                          parse_constant=reject_number)
    except RecursionError:
        # Pathological nesting must fail inside the ValueError contract, not as a crash.
        raise ValueError("JSON nesting too deep") from None


def keys(d, fields):
    require(type(d) is dict and set(d) == set(fields.split()), "fields: "+fields)


def sequence(v, n):
    require(type(v) is list and len(v) == n, "array length")


def integers(v, n):
    sequence(v, n)
    require(all(is_int(x) for x in v), "integer array")
    return tuple(v)


def fraction(v):
    a, b = integers(v, 2)
    require(b > 0, "denominator")
    f = Q(a, b)
    require(f.denominator == b, "unreduced fraction")
    return f


def coordinates(raw, n):
    sequence(raw, n)
    return tuple(integers(v, 2) for v in raw)


def parse_patch(lat, k, obj):
    keys(obj, "sites permutations terms floor blocks")
    sites = patch(lat, k)
    n = len(sites)
    require(coordinates(obj["sites"], n) == sites, "patch geometry")
    perms = spatial(lat, sites)
    sequence(obj["permutations"], len(perms))
    require(tuple(integers(p, n) for p in obj["permutations"]) == perms, "spatial actions")
    for i, p in enumerate(perms):
        require(sorted(p) == list(range(n)), "bijection")
        for j, q in enumerate(perms):
            require(tuple(p[u] for u in q) == perms[i ^ j], "reflection group")
    sequence(obj["blocks"], 2*len(perms))
    for v in obj["blocks"]:
        keys(v, "size sha256")
        require(is_int(v["size"]) and v["size"] > 0 and type(v["sha256"]) is str
                and len(v["sha256"]) == 64, "block descriptor")
    require(is_int(obj["floor"]), "integer floor")
    table = {}
    raw = obj["terms"]
    require(type(raw) is list and 0 < len(raw) <= 4000, "term count")
    for entry in raw:
        sequence(entry, 2)
        c, edges = entry
        require(is_int(c) and c != 0, "integer coefficient")
        require(type(edges) is list and len(edges) in (1,2), "matching length")
        t = tuple(integers(e, 2) for e in edges)
        ids = [x for e in t for x in e]
        require(len(set(ids)) == len(ids) and min(ids) >= 0 and max(ids) < n, "term indices")
        images = {image_term(t, p) for p in perms}
        require(t == min(images) and t not in table, "term representative")
        for u in images:
            table[u] = c
    return (sites, perms, table, obj["floor"])


def universe(lat, parsed):
    for sites, _, terms, _ in parsed:
        for t, c in terms.items():
            yield tuple((sites[i], sites[j]) for i,j in t), c


def sum_rule(lat, parsed, den, constant, coupling):
    period = 2 if lat == "ss" else 1
    weights = Counter()
    for coords, c in universe(lat, parsed):
        weights[orbit(lat, coords)] += c
    expected = Counter()
    for x,y in product(range(period), repeat=2):
        for a,b,i in bonds(lat, x, y):
            expected[orbit(lat, [(a,b)])] += den*coupling[i]/(2*period**2)
    require(weights == expected, "plane orbit weights")
    require(2*constant == -sum(expected.values()), "identity coefficient")
    return len(weights)


def torus(lat, parsed, den, constant, coupling, side):
    """Literal periodic images. Aggregate orientations first, then translate."""
    ss = lat == "ss"
    h = 2 if ss else 1
    require(side >= 6 and side % h == 0, "torus size")
    rotations = 4 if ss else 6
    def code(x, y):
        return (x % side)*side + y % side

    def images(x, y):
        out = []
        for u, v in ((x,y), (y,x)):
            for _ in range(rotations):
                out.append(code(u,v))
                if ss:
                    u,v = 2-v, 1+u
                else:
                    u,v = -v, u+v
        return out

    total = Counter()
    for sites, _, terms, _ in parsed:
        maps = list(zip(*(images(*v) for v in sites)))
        require(all(len(set(p)) == len(sites) for p in maps), "patch wraps onto itself")
        for p in maps:
            for t,c in terms.items():
                total[image_term(t,p)] += c
    got = Counter()
    expected = Counter()
    n = side*side
    for x,y in product(range(0,side,h), repeat=2):
        p = [code(u+x,v+y) for u,v in product(range(side), repeat=2)]
        for t,c in total.items():
            if c:
                got[image_term(t,p)] += c*h*h
    # The orientational denominator stays cleared on both sides.
    m = den*2*rotations
    for x,y in product(range(side), repeat=2):
        if ss:
            steps = [(1,0,0),(0,1,0)]
            if x % 2 == 0:
                steps.append((1 if y % 2 == 0 else -1, 1, 1))
        else:
            steps = [(1,0,0),(0,1,0),(-1,1,0),(1,1,1),(-2,1,1),(-1,2,1)]
        for u,v,k in steps:
            t = canon([(code(x,y),code(x+u,y+v))])
            expected[t] += m*coupling[k]/2
    require(got == expected and 2*constant*n*2*rotations == -sum(expected.values()),
            "periodic weights")


def square_root(a):
    require(a > 0, "nonpositive pivot")
    x = 1 << ((a.bit_length()+1)//2)
    while True:
        y = (x + a//x)//2
        if y >= x:
            return x
        x = y


def check_matrix(matrix):
    n = len(matrix)
    require(n > 0 and all(len(r) == n for r in matrix), "square block")
    for i,r in enumerate(matrix):
        require(all(is_int(t) for t in r) and all(r[j] == matrix[j][i] for j in range(i)),
                "integer symmetric block")


def cholesky(matrix):
    """Construct integer L and check every entry of K M - L L^T by row dominance."""
    check_matrix(matrix)
    bits = max(row[i].bit_length() for i,row in enumerate(matrix))
    scale = 1 << (bits + 2*len(matrix).bit_length() + 12)
    reserve = scale//4
    factors, slack = [], []
    for i, row in enumerate(matrix):
        a = []
        radius = 0
        for j, b in enumerate(factors):
            residual = scale*row[j] - sum(map(mul, a, b))
            t = (residual + b[-1]//2)//b[-1]
            error = abs(residual - t*b[-1])
            slack[j] -= error
            radius += error
            a.append(t)
        d = scale*row[i] - sum(map(mul, a, a))
        t = square_root(d-reserve)
        slack.append(d-t*t-radius)
        a.append(t)
        factors.append(a)
    require(min(slack) > 0, "Cholesky residual")
    return min(slack)


def semidefinite_ldl(matrix):
    """Exact Schur complements including zero pivots, for the singular control."""
    check_matrix(matrix)
    a = [list(map(Q, row)) for row in matrix]
    for i, row in enumerate(a):
        d = row[i]
        active = [j for j in range(i+1,len(a)) if row[j]]
        require(d >= 0 and (d or not active), "semidefinite pivot")
        for j in active:
            r = row[j]/d
            for k in active:
                if k >= j:
                    a[j][k] -= r*row[k]


def blocks(parsed_patch):
    sites, perms, terms, bottom = parsed_patch
    pairs, doubles = [], []
    for t,c in terms.items():
        z = [(1 << i) | (1 << j) for i,j in t]
        if len(z) == 1:
            pairs.append((z[0],c))
        else:
            doubles.append((*z,c))
    for index, reps, sizes in sectors(perms):
        M = []
        lookup = index.get
        for i, state in enumerate(reps):
            row = [0]*len(reps)
            row[i] = -bottom
            for mask,c in pairs:
                z = state & mask
                j = lookup(state ^ mask if z and z != mask else state, 0)
                if j:
                    row[abs(j)-1] += c if j > 0 else -c
            for m,p,c in doubles:
                z,w = state & m, state & p
                v = state ^ m if z and z != m else state
                if w and w != p:
                    v ^= p
                j = lookup(v, 0)
                if j:
                    row[abs(j)-1] += c if j > 0 else -c
            M.append([t*sizes[i] for t in row])
        yield M


def descriptor(matrix):
    digest = sha256()
    for row in matrix:
        digest.update((",".join(map(str,row))+"\n").encode("ascii"))
    return dict(size=len(matrix), sha256=digest.hexdigest())


def tile_energy(lat, tile, coupling):
    keys(tile, "lx ly sites amplitudes")
    lx, ly = tile["lx"], tile["ly"]
    require(is_int(lx) and is_int(ly) and lx > 0 and ly > 0, "positive tile dimensions")
    n = lx*ly
    require(2 <= n <= 16 and n%2 == 0, "tile area")
    require(lat != "ss" or lx%2 == ly%2 == 0, "tile periods")
    sites = coordinates(tile["sites"], n)
    require(len({(x%lx,y%ly) for x,y in sites}) == n, "tile transversal")
    # One entry per complement pair. Same sign fixes spin reversal exactly.
    states = masks(n)
    v = integers(tile["amplitudes"], len(states)//2)
    psi = dict(zip(states, v+v[::-1]))
    norm = 0
    for c in v:
        norm += 2*c*c
    require(norm > 0, "zero vector")
    # Anchor physical bonds by their actual first endpoint, including SS / diagonals.
    energy = Q(0)
    for i,(x,y) in enumerate(sites):
        for u,w,k in bonds(lat,x,y):
            if u != (x,y) or w not in sites:
                continue
            energy += coupling[k]*correlation(psi, norm, i, sites.index(w))
        if lat == "ss" and x%2 == 0 and y%2 == 1 and (x-1,y+1) in sites:
            energy += coupling[1]*correlation(psi, norm, i, sites.index((x-1,y+1)))
    return energy/n


def correlation(psi, norm, i, j):
    mask = (1 << i) | (1 << j)
    numerator = 0
    for z,c in psi.items():
        k = z & mask
        numerator += c*(2*psi[z ^ mask]-c) if k and k != mask else c*c
    return Q(numerator,4*norm)


def roster():
    return [(lat, a, b) for lat,pairs in GRID.items() for a,b in pairs]


def filename(job):
    lat,a,b = job
    return f"{lat}_{a}_{b}.json"


def couplings(lat, q):
    return {"J":[q.numerator,q.denominator],"Jp":[1,1]} if lat == "ss" else {
        "J1":[1,1],"J2":[q.numerator,q.denominator]}


def verify(obj, job, periodic=False):
    lat,a,b = job
    q = Q(a,b)
    control = (lat == "ss" and q == Q(1,2))
    keys(obj, "lattice couplings denominator identity patches e_lb tile e_ub")
    require(obj["lattice"] == lat, "model")
    expected = couplings(lat,q)
    data = obj["couplings"]
    keys(data, " ".join(expected))
    coupling = tuple(fraction(data[k]) for k in expected)
    require(data == expected, "target couplings")
    den, c = obj["denominator"], obj["identity"]
    require(is_int(den) and den == 10**7 and is_int(c), "integer scale")
    low, high = fraction(obj["e_lb"]), fraction(obj["e_ub"])
    raw = obj["patches"]
    sequence(raw, 2 if lat == "ss" and not control else 1)
    ps = [parse_patch(lat,k,p) for k,p in enumerate(raw)]
    require(den*low == c+sum(p[-1] for p in ps), "floor normalization")
    require(low <= high and (not control or low == high == Q(-3,8)), "enclosure")
    actual = tile_energy(lat,obj["tile"],coupling)
    require(actual == high, "tile quotient")
    classes = sum_rule(lat,ps,den,c,coupling)
    if periodic:
        for side in (6,8):
            torus(lat,ps,den,c,coupling,side)
    dimensions = []
    for p, form in zip(ps,raw):
        for M, record in zip(blocks(p),form["blocks"],strict=True):
            require(descriptor(M) == record, "block commitment")
            if control:
                semidefinite_ldl(M)
            else:
                cholesky(M)
            dimensions.append(len(M))
    return (low,high,classes,len(dimensions),sum(dimensions))


def run_job(arg):
    job, periodic = arg
    path = ROOT/filename(job)
    return verify(loads(path.read_bytes()),job,periodic)


def main():
    import multiprocessing
    parser = argparse.ArgumentParser()
    parser.add_argument("--torus-check", action="store_true")
    parser.add_argument("--jobs", type=int, choices=range(1,5), default=4)
    args = parser.parse_args()
    jobs = roster()
    require({p.name for p in ROOT.iterdir()} == {filename(k) for k in jobs}, "certificate roster")
    work = [(job,args.torus_check) for job in jobs]
    if args.jobs == 1:
        results = list(map(run_job,work))
    else:
        with multiprocessing.get_context("fork").Pool(args.jobs) as pool:
            results = pool.map(run_job,work,chunksize=1)
    print("Exact energy enclosures per site")
    if args.torus_check:
        print("Periodic coefficient checks on 6x6 and 8x8")
    for job,(low,high,n,b,d) in zip(jobs,results):
        print(f"PASS {filename(job)}  [{low}, {high}]  classes={n} blocks={b} dimension={d}")
    print(f"PASS {len(results)} enclosures, {sum(r[3] for r in results)} positive semidefinite blocks")


if __name__ == "__main__":
    main()
