#!/usr/bin/env python3
"""Independent exact replay. Inputs are the raw JSONs, with no manifest,
candidate code or saved matrices. Run with python3 -I -B.
"""
from array import array
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb
import os
from pathlib import Path
import sys

SOURCE = Path(__file__).resolve().parent / "certificates"
POINTS = {"0p0": Q(0), "0p25": Q(1,4), "0p5": Q(1,2), "0p55": Q(11,20),
          "0p6": Q(3,5), "1p0": Q(1)}
SPEC = {
    "chain_J2_0p0_13site": ("chain", Q(0), 13),
    "chain_J2_0p0_aux_8site": ("chain", Q(0), 8),
    "chain_J2_0p5_majumdar_ghosh_3site": ("chain", Q(1,2), 3),
    "kagome_aux_star12": ("kagome", Q(0), 12),
    "kagome_k14": ("kagome", Q(0), 14),
    "triangular_t14": ("triangular", Q(0), 14),
    "square_J2_0p5_aux_diamond13_6spin": ("square", Q(1,2), 13),
    "square_J2_1p0_r44": ("square", Q(1), 16),
}
for token, value in POINTS.items():
    SPEC[f"square_J2_{token}_b16"] = ("square", value, 16)
    SPEC[f"square_J2_{token}_upper_tile4x4"] = ("square", value, 0)


def check(ok, what):
    if not ok:
        raise ValueError(what)


def invalid(s):
    raise ValueError("Numeric token is not an integer: " + s)


def unique(entries):
    obj = dict(entries)
    check(len(obj) == len(entries), "repeated JSON key")
    return obj


def ints(values, length):
    check(type(values) is list and len(values) == length and
          all(type(t) is int for t in values), "integer array")
    return tuple(values)


def ratio(values):
    a, b = ints(values, 2)
    check(b > 0, "nonpositive rational denominator")
    return Q(a,b)


def axes(lattice):
    # Columns of a metric-preserving integral frame. Enumerate by the
    # lengths of e1, e2 and e1-e2, without prescribing rotations.
    if lattice == "chain":
        return [((x,0),(0,1)) for x in (-1,1)]
    skew = int(lattice != "square")
    unit = [(x,y) for x,y in product(range(-1,2),repeat=2)
            if x*x + y*y + skew*x*y == 1]
    frames = [(a,b) for a,b in product(unit,repeat=2)
              for x,y in [(a[0]-b[0],a[1]-b[1])]
              if x*x + y*y + skew*x*y == 2-skew]
    check(len(frames) == 8+4*skew and
          all(abs(u*y-v*x) == 1 for (u,v),(x,y) in frames), "isometries")
    return frames


def embed(frame, site):
    (a,b),(c,d) = frame
    x,y = site
    return (x*a+y*c,x*b+y*d)


def site_ok(lat, a):
    if lat == "chain":
        return a[1] == 0
    return lat != "kagome" or any(t % 2 for t in a)


def cell(lat):
    return (2,3) if lat == "kagome" else (1,1)


def inside_cell(pairs, step):
    # One representative modulo translations ONLY. Anchor the lower
    # corner of the coordinate bounding box, not any particular vertex.
    pts = [z for pair in pairs for z in pair]
    dx = min(x for x,y in pts) // step * step
    dy = min(y for x,y in pts) // step * step
    return tuple(sorted(tuple(sorted((x-dx,y-dy) for x,y in pair)) for pair in pairs))


def targets(lat, j):
    step, count = cell(lat)
    atoms = [a for a in product(range(step),repeat=2) if site_ok(lat,a)]
    check(len(atoms) == count, "cell size")
    incidence = Counter()
    for x,y in atoms:
        for u,v in product(range(-2,3),repeat=2):
            b = x+u,y+v
            if not site_ok(lat,b):
                continue
            d2 = u*u + v*v + (u*v if lat in ("triangular","kagome") else 0)
            if d2 == 1:
                kind = 1
            elif (d2 == 2 and lat == "square") or (d2 == 4 and lat == "chain"):
                kind = 2
            else:
                continue
            incidence[inside_cell([((x,y),b)],step),kind] += 1
    check(set(incidence.values()) == {2}, "directed incidence")
    counts = Counter(k for _,k in incidence)
    check((counts[1],counts[2]) == {"chain":(1,1),"square":(2,2),
          "triangular":(3,0),"kagome":(6,0)}[lat], "undirected bond counts")
    return {edge: Q(1) if k == 1 else j for edge,k in incidence}


def permutation_of(p, s):
    return sum(1 << k for i,k in enumerate(p) if s & (1 << i))


def local_algebra():
    # Exhaust the local 2r-spin supports. For any relabeling of these
    # supports the same test applies, and spectator sites commute.
    for r in (1,2,3):
        perm = tuple(k ^ 1 for k in range(2*r))
        for s in range(1 << (2*r)):
            t = permutation_of(perm,s)
            check(t.bit_count() == s.bit_count() and permutation_of(perm,t) == s,
                  "Sz or self-adjoint swap")
            for bit in (0,1):
                def ladder(x):
                    return [x ^ (1 << i) for i in range(2*r) if ((x >> i)&1) == bit]
                check(sorted(permutation_of(perm,v) for v in ladder(s)) == sorted(ladder(t)),
                      "local ladder commutation")
            if r == 1:
                diag = 1 if s in (0,3) else -1
                check(all(2*(u == t)-(u == s) == diag*(u == s)+2*(s != t)*(u == t)
                          for u in range(4)), "4S.S = 2P-I")


def relabel(pi, g):
    return tuple(sorted((min(g[i],g[j]), max(g[i],g[j])) for i,j in pi))


def reconstruct(data, lat, n, frames):
    coords = [ints(a,2) for a in data["sites"]]
    check(len(set(coords)) == len(coords) == n and all(site_ok(lat,x) for x in coords),
          "site locations")
    step,_ = cell(lat)
    legal = set()
    for frame in frames:
        copy = [embed(frame,a) for a in coords]
        for x,y in coords:
            dx,dy = x-copy[0][0], y-copy[0][1]
            if dx % step or dy % step:
                continue
            moved = [(u+dx,v+dy) for u,v in copy]
            if set(moved) == set(coords):
                legal.add(tuple(coords.index(z) for z in moved))
    group = {ints(g,n) for g in data["group"]}
    check(len(group) == len(data["group"]) and group <= legal and
          tuple(range(n)) in group, "geometric group")
    for g,h in product(group,repeat=2):
        check(tuple(g[j] for j in h) in group, "closure")
    table = {}
    for coeff, raw in data["terms"]:
        check(type(coeff) is int and type(raw) is list and 1 <= len(raw) <= 3,
              "operator type")
        pi = [ints(z,2) for z in raw]
        check(all(0 <= a < b < n for a,b in pi), "bond endpoints")
        for z in {relabel(pi,g) for g in group}:
            labels = [i for e in z for i in e]
            check(len(set(labels)) == 2*len(z), "disjoint local supports")
            check(z not in table, "duplicate swap")
            table[z] = coeff
    for g in group:
        check({relabel(z,g):v for z,v in table.items()} == table, "non-invariant W")
    return coords,group,table


def average(lat, j, coords, frames, table, d, ident, bound):
    step,c = cell(lat)
    # Expand the fully materialized operator in units 1/(8D).
    # Each factor 2P contributes 1 + 4 S.S.
    poly = Counter({():8*ident})
    for matching,v in table.items():
        for k in range(len(matching)+1):
            for selection in combinations(matching,k):
                poly[selection] += v*(8 >> len(matching))*4**k
    check(poly.pop(()) == 0, "identity in W")
    rotated = [[embed(f,x) for x in coords] for f in frames]
    span = max(max(t)-min(t) for pts in rotated for t in zip(*pts))
    side = (span//step+1)*step
    for length in ({side,10} if lat == "square" else {side}):
        check(all(len({(x%length,y%length) for x,y in pts}) == len(coords)
                  for pts in rotated), "periodic collision")
    totals, unrotated, orbits = Counter(),Counter(),set()
    for edges, v in poly.items():
        keys = [inside_cell([(p[a],p[b]) for a,b in edges],step) for p in rotated]
        orbits.add(min(keys))
        unrotated[inside_cell([(coords[a],coords[b]) for a,b in edges],step)] += v
        for key in keys:
            totals[key] += v
    target = targets(lat,j)
    scaled = 8*d*len(frames)
    check(all(totals[k] == target.get(k,0)*scaled for k in totals.keys() | target.keys()),
          "translation-resolved spin polynomial")
    shift = -c*bound
    check(shift*Q(1,c) == -bound, "per-site scalar")
    by_size = [sum(len(a)==r for a in table) for r in (1,2,3)]
    before = sum(len(k)>1 and v!=0 for k,v in unrotated.items())
    return (f"terms(2,4,6)={','.join(map(str,by_size))} sumAbs={sum(map(abs,table.values()))}"
            f" orbits={len(orbits)} translations={len(totals)} multiBeforePG={before}"
            f" residual=0 scalar/cell={shift} L>={side}")


def fourier_basis(states, group, n):
    # Choose a largest elementary 2-subgroup by exhaustive set search.
    # The independent generators index a Walsh transform. No omitted partners.
    ident = tuple(range(n))
    order_two = sorted(g for g in group if g != ident and all(g[g[k]]==k for k in ident))
    def span(gens):
        sub = [ident]
        for g in gens:
            if g in sub or any(g[h[k]] != h[g[k]] for h in sub for k in ident):
                return []
            sub.extend([tuple(g[i] for i in h) for h in sub])
        return sub
    spatial = max((span(gens) for size in range(len(order_two)+1)
                   for gens in combinations(order_two,size)),key=len)
    actions = [{s:permutation_of(g,s) for s in states} for g in spatial]
    if n % 2 == 0:
        actions += [{s:((1 << n)-1)-v for s,v in a.items()} for a in actions]
    size = len(actions)
    for u,v in product(range(size),repeat=2):
        check(all(actions[u][actions[v][s]] == actions[u ^ v][s] for s in states),
              "Walsh group action")
    orbits = []
    seen = set()
    dims = [0]*size
    for s in states:
        if s in seen:
            continue
        images = tuple(a[s] for a in actions)
        members = sorted(set(images))
        seen.update(members)
        vectors = {}
        for char in range(size):
            signs = {v: (-1)**((char & t).bit_count()) for t,v in enumerate(images)}
            if any(signs[v] != (-1)**((char & t).bit_count()) for t,v in enumerate(images)):
                continue
            vectors[char] = signs
            dims[char] += 1
        check(len(vectors) == len(members) and
              all(sum(a[x]*b[x] for x in members) == 0
                  for a,b in combinations(vectors.values(),2)), "local Walsh basis")
        orbits.append((members, vectors, images))
    check(len(seen) == sum(dims) == len(states) == comb(n,n//2), "middle-space coverage")
    return actions,orbits,dims


def bareiss_psd(rows):
    # Fraction-free congruences, including an exact test for a null row.
    a = [list(x) for x in rows]
    prev, rank = 1, 0
    while a:
        top = a.pop(0)
        p = top[0]
        check(p >= 0, "negative Bareiss pivot")
        if not p:
            check(not any(top), "off-diagonal on null coordinate")
            continue
        rank += 1
        for i,row in enumerate(a,1):
            for k in range(len(row)):
                row[k],rem = divmod(p*row[k]-top[i]*top[i+k],prev)
                check(rem == 0, "inexact Bareiss division")
        prev = p
    return rank


def edge_psd(rows):
    """Split an integer quadratic form into weighted squares, signed edge
    squares and nonnegative coordinate squares. No square roots or global
    shift. rows[i] is the triangle starting at column i.

    Radix 2^112 is used only for vector dot products of earlier factors.
    Each coordinate's weighted square budget is checked *before* storing
    a factor. Thus every prefix dot product has magnitude < 2^107.
    """
    n = len(rows)
    if n <= 80:
        return bareiss_psd(rows)
    check(all(len(row)==n-i and row[0]>0 for i,row in enumerate(rows)), "positive diagonal")
    peak = max(row[0] for row in rows)
    scale_bits = 107-peak.bit_length()
    check(scale_bits >= 0, "scale")
    budget = [row[0] << scale_bits for row in rows]
    B = 1 << 35
    radix_bits = 112
    centre = 1 << (radix_bits-1)
    bias = [0]
    for _ in range(n):
        bias.append((bias[-1] << radix_bits)+centre)
    weights = []
    history = [[] for _ in range(n)]
    for i,row in enumerate(rows):
        # Drop old low-degree coefficients in batches. Nearest integer
        # division drops precisely these signed digits, even for negatives.
        if i and i % 48 == 0:
            cut = 48*radix_bits
            mid = 1 << (cut-1)
            weights = [(w+mid) >> cut for w in weights]
        tail = n-1-i
        check(len(history[i]) == len(weights) == i, "factor history")
        # Select the trailing Gram entries j>i. All coefficients are small
        # by the diagonal budgets, so this packs *exact* signed integers.
        total = sum(w*x for x,w in zip(history[i],weights) if x)
        history[i] = None
        drop = radix_bits*(i%48+1)
        high = (total+(1 << (drop-1))) >> drop
        raw = (high+bias[tail]).to_bytes(14*tail,"little")
        # Choose the largest positive integral weight guaranteed to pay
        # for the worst possible sum of outgoing edge-square costs.
        p = budget[i] // (B*B + tail*(B//2))
        check(p > 0, f"exhausted diagonal at {i} of {n}")
        unit = B*p
        cost = B*unit
        pieces = []
        for k in range(tail):
            j = i+1+k
            dot = int.from_bytes(raw[k*14:k*14+14],"little")-centre
            target = (row[1+k] << scale_bits)-dot
            b = (target+unit//2)//unit
            edge = abs(target-unit*b)
            cost += edge
            budget[j] -= p*b*b+edge
            if budget[j] < 0:
                raise ValueError(f"edge budget at {j} after {i}")
            history[j].append(b)
            pieces.append((centre+p*b).to_bytes(14,"little"))
        check(cost <= budget[i], "pivot edge costs")
        weights.append((int.from_bytes(b"".join(pieces),"little")-bias[tail]) << drop)
    return n


def matrix_proof(n, group, table, scalar, multiple):
    states = [s for s in range(1 << n) if s.bit_count() == (n+1)//2]
    actions,orbits,dims = fourier_basis(states,group,n)
    index = {members[0]: i for i,(members,_,_) in enumerate(orbits)}
    lengths = [len(m) for m,_,_ in orbits]
    locations = [{i:k for k,i in enumerate(i for i,(_,vs,_) in enumerate(orbits)
                                              if h in vs)} for h in range(len(dims))]
    matrices = [[array("q",[0])*(d-i) for i in range(d)] for d in dims]
    # Every column of the unrestricted middle-sector matrix is evaluated.
    # A two-bit mask moves exactly when its intersection has weight one.
    masks = sorted({(1<<a)+(1<<b) for z in table for a,b in z})
    lookup = {m:i+1 for i,m in enumerate(masks)}
    moves = [(v*multiple, *([lookup[(1<<a)+(1<<b)] for a,b in z]+[0]*(3-len(z))))
             for z,v in table.items()]
    def column(s):
        diff = [0]+[m if (s&m).bit_count()==1 else 0 for m in masks]
        result = {s:scalar}
        for val,u,v,w in moves:
            t = s ^ (diff[u] | diff[v] | diff[w])
            result[t] = result.get(t,0)+val
        return result

    raw_trace = 0
    for i,(members, vectors, images) in enumerate(orbits):
        cols = {s:column(s) for s in members}
        raw_trace += sum(cols[s][s] for s in members)
        source = cols[members[0]]
        for move,t in zip(actions,images):
            check({move[y]:x for y,x in source.items()} == cols[t], "matrix covariance")
        # v_h has coefficient +1 at the least member. Read the action at
        # target representatives, then multiply by the target squared norm.
        picks = [(s,index[t],v*lengths[index[t]]) for s,col in cols.items()
                 for t,v in col.items() if t in index and v]
        for h,signs in vectors.items():
            ix,mat = locations[h],matrices[h]
            a = ix[i]
            sums = defaultdict(int)
            for s,r,v in picks:
                sums[r] += signs[s]*v
            for r,v in sums.items():
                if v:
                    check(r in ix, "leak into an incompatible orbit")
                    b = ix[r]
                    if b >= a:
                        mat[a][b-a] = v
            for r,b in ix.items():
                if b >= a:
                    break
                if mat[b][a-b] != sums.get(r,0):
                    raise ValueError("asymmetric block")
    trace = sum(Q(matrices[h][b][0],lengths[r]) for h,ix in enumerate(locations)
                for r,b in ix.items())
    check(trace == raw_trace, "trace mismatch")
    ranks = [edge_psd(mat) for mat in matrices]
    extra = ""
    if n in (3,8,12):
        # Second construction: literally permute one-site occupation labels
        # and form the unreduced triangle, with no spatial or flip quotient.
        perms = []
        for z,v in table.items():
            p = list(range(n))
            for a,b in z:
                p[a],p[b] = b,a
            perms.append((tuple(p),v*multiple))
        direct = []
        for a,s in enumerate(states):
            amps = Counter({s:scalar})
            for perm,value in perms:
                amps[permutation_of(perm,s)] += value
            check(amps == Counter(column(s)), "direct column mismatch")
            direct.append([amps[t] for t in states[a:]])
        rank = edge_psd(direct)
        check(rank == sum(ranks), "unreduced rank disagreement")
        extra = f" directSzRank={rank}/{len(states)}"
    return (f"2Sz={n%2} blocks={'+'.join(map(str,dims))}={sum(dims)}"
            f" rank={sum(ranks)} trace={raw_trace}{extra}")


def lower(obj,lat,j,n,bound):
    frames = axes(lat)
    coords,group,table = reconstruct(obj,lat,n,frames)
    d,ident = obj["denominator"],obj["identity"]
    check(type(d) is type(ident) is int and d > 0,"W scaling")
    summary = average(lat,j,coords,frames,table,d,ident,bound)
    e = bound*cell(lat)[1]
    scalar = ident*e.denominator - d*e.numerator
    proof = matrix_proof(n, group, table, scalar, e.denominator)
    return (f"n={n} G={len(group)} {summary}\n  {proof}")


def tile(obj,j,bound):
    check(ints(obj["tile"],2) == (4,4), "4x4 tile")
    points = list(product(range(4),repeat=2))
    maps = []
    for f in axes("square"):
        sites = [embed(f,(2*x-3,2*y-3)) for x,y in points]
        maps.append(tuple(points.index(((a+3)//2,(b+3)//2)) for a,b in sites))
    vector = {}
    for entry in obj["amplitudes"]:
        x,a = ints(entry,2)
        check(0 <= x < 65536 and x.bit_count() == 8,"tile Sz")
        orbit = {permutation_of(p,x)^flip for p in maps for flip in (0,65535)}
        check(not orbit.intersection(vector),"tile duplicate")
        vector.update(dict.fromkeys(orbit,a))
    norm = sum(a*a for a in vector.values())
    check(norm > 0 and all(vector[65535-x]==a for x,a in vector.items()),"norm or flip")
    raised = Counter()
    for i in range(16):
        moment, transverse = 0,0
        mask = 1 << i
        for x,a in vector.items():
            if x & mask:
                moment += a*a
            else:
                moment -= a*a
                raised[x+mask] += a
                transverse += a*vector.get(x+mask,0)
        check(moment == transverse == 0,"nonzero local moment")
    # For each unordered internal bond, 4 S.S = I - 2 (|01>-|10>)(h.c.).
    counts, four = Counter(),Counter()
    for r,s in combinations(range(16),2):
        dist = sum((x-y)**2 for x,y in zip(points[r],points[s]))
        if dist in (1,2):
            counts[dist] += 1
            i,k = 1 << r,1 << s
            loss = sum((a-vector.get(x^i^k,0))**2 for x,a in vector.items()
                       if (x&i != 0) != (x&k != 0))
            # Include missing partners with zero amplitude.
            loss += sum(a*a for x,a in vector.items()
                        if (x&i != 0) != (x&k != 0) and x^i^k not in vector)
            four[dist] += norm-loss
    check(counts == {1:24,2:18},"tile edges")
    energy = (four[1]+j*four[2])*Q(1,64*norm)
    check(energy <= bound, "Rayleigh quotient")
    return (f"states={len(vector)} norm2={norm} moments=0 SplusNorm2={sum(a*a for a in raised.values())}"
            f" fourNN={four[1]} fourNNN={four[2]}\n  Rayleigh/site={energy} slack={bound-energy}")


def verify(path):
    raw = path.read_bytes()
    obj = json.loads(raw,object_pairs_hook=unique,parse_float=invalid,parse_constant=invalid)
    lat,j,n = SPEC[path.stem]
    fields = {"lattice","couplings","kind"} | (
        {"sites","terms","group","identity","denominator","e_lb"} if n else
        {"tile","amplitudes","e_ub"})
    check(set(obj)==fields and obj["kind"]==("lower" if n else "upper") and
          obj["lattice"]==lat, "schema or model")
    expected = {"J1":Q(1)}
    if lat in ("chain","square"):
        expected["J2"] = j
    check({k:ratio(v) for k,v in obj["couplings"].items()} == expected, "couplings")
    e = ratio(obj["e_lb" if n else "e_ub"])
    detail = lower(obj,lat,j,n,e) if n else tile(obj,j,e)
    output = (f"PASS {path.name} sha256={sha256(raw).hexdigest()}\n  {lat} J2={j} "
              f"e/site {'>=' if n else '<='} {e} {detail}")
    return (e.numerator,e.denominator,output)


def main():
    local_algebra()
    files = sorted(SOURCE.glob("*.json"))
    check({p.stem for p in files} == set(SPEC) and len(files) == 20, "inventory")
    if sys.argv[1:]:
        names = set(sys.argv[1:])
        files = [p for p in files if p.name in names]
        check(len(files)==len(names),"unrecognized file")
    check(os.environ.get("CUDA_VISIBLE_DEVICES")=="" and os.environ.get("OMP_NUM_THREADS")=="1"
          and os.environ.get("OPENBLAS_NUM_THREADS")=="1","CPU environment")
    print("Local swaps checked on support sizes 2,4,6. Integer edge-square / Bareiss proofs.", flush=True)
    # Separate processes only for independent files, deterministic output.
    if len(files) == 1:
        results = {files[0]:verify(files[0])}
    else:
        from concurrent.futures import ProcessPoolExecutor
        import multiprocessing
        order = sorted(files,key=lambda p: (-SPEC[p.stem][2],p.name))
        with ProcessPoolExecutor(max_workers=6,mp_context=multiprocessing.get_context("fork")) as pool:
            results = dict(zip(order,pool.map(verify,order)))
    windows = defaultdict(lambda: [[],[Q(-3,8)]])
    for p in files:
        a,b,receipt = results[p]
        print(receipt)
        lat,j,n = SPEC[p.stem]
        windows[lat,j][int(n==0)].append(Q(a,b))
    if len(files)==20:
        for (lat,j),(lo,hi) in sorted(windows.items()):
            l,u = max(lo),min(hi)
            check(l<=u, "inconsistent bounds")
            print(f"{lat} J2={j} [{l},{u}] width={u-l}")
        print("PASS 14 lower, 6 upper")


if __name__ == "__main__":
    main()
