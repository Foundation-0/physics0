"""Optional CPU-only dual SDP search and finite-tile optimization."""
import os
from pathlib import Path
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, product
from collections import defaultdict
from fractions import Fraction as Q
import json
import argparse

os.environ["CUDA_VISIBLE_DEVICES"] = ""
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy import sparse, optimize, linalg

spec = spec_from_file_location("replay", Path(__file__).with_name("verify_kagome_kitaev_lti.py"))
v = module_from_spec(spec)
spec.loader.exec_module(v)
KG, KH = v.KG, v.KH


def words(lat, s):
    for k in (2, 4):
        for ids in combinations(range(len(s)), k):
            if k == 4 and max(v.sq(v.add(s[i], v.neg(s[j]))) for i, j in combinations(ids, 2)) > 7:
                continue
            if lat == KG:
                for j in range(1, k):
                    match = ((ids[0], ids[j]),)
                    if k == 4:
                        match += (tuple(i for i in ids[1:] if i != ids[j]),)
                    yield match
            else:
                for axes in product(range(3), repeat=k):
                    if all(axes.count(a) % 2 == 0 for a in range(3)):
                        yield tuple(zip(ids, axes))


def classes(lat, names):
    if lat == "af":
        cats = defaultdict(list)
        sites, sym = v.patch("halo"), v.sym("halo")
        p = v.BASE[KH][0]
        cats[v.orbit(KH, ((p, v.add(p, v.AXES[0])),), matching=True)]
        for term in words(KG, sites):
            group = sorted({v.image(KG, term, g) for g in sym})
            if group[0] == term:
                cats[v.orbit(KH, v.image(KG, term, sites), matching=True)].append((0, group))
        return [c for c in cats.values() if len(c) > 1]
    p = v.BASE[lat][0]
    cats = defaultdict(list)
    if lat == KG:
        for q, _ in v.edges(lat, p):
            cats[v.orbit(lat, ((p, q),))]
    else:
        q = v.add(p, v.AXES[0])
        for a in (0, 1):
            cats[v.orbit(lat, ((p, a), (q, a)))]
    if len(cats) != 2:
        raise ValueError("classes")
    for layer, name in enumerate(names):
        s = v.patch(name)
        sym = v.sym(name)
        for term in words(lat, s):
            group = sorted({v.image(lat, term, g) for g in sym})
            if term == group[0]:
                cats[v.orbit(lat, v.image(lat, term, s))].append((layer, group))
    return [c for i, c in enumerate(cats.values()) if i < 2 or len(c) > 1]


def setup(lat):
    names = ("halo",) if lat == "af" else (("pair",) if lat == KH else ("star", "bow"))
    cats = classes(lat, names)
    if lat == "af":
        lat = KG
    sizes, ends, stats = [], [0], []
    for name in names:
        sect = v.sectors(name)
        ns = [len(t[1]) for t in sect]
        norms = np.concatenate([t[2] for t in sect])
        z = np.concatenate([t[1] for t in sect]).astype(np.int32)
        sector = np.repeat(np.arange(len(ns)), ns)
        start = np.repeat(np.cumsum([0] + ns[:-1]), ns)
        lookup = np.array([[t[0].get(i, 0) for i in range(1 << len(v.patch(name)))] for t in sect])
        sizes.extend(ns)
        ends.append(len(sizes))
        stats.append((z, lookup, sector, norms, start))
    cuts = np.cumsum([0] + [n*n for n in sizes])

    def column(layer, group):
        z, lookup, idx, weights, start = stats[layer]
        offsets = np.concatenate([cuts[j]+np.arange(sizes[j])*sizes[j]
                                  for j in range(ends[layer], ends[layer+1])])
        rr, vv = [], []
        for t in group:
            ops = v.masks(lat, t)
            if lat == KG:
                dest = z.copy()
                sign = 1
                for mask in ops:
                    dest ^= mask*((z & mask) != 0)*((z & mask) != mask)
            else:
                flip, phase, s = ops
                dest = z ^ flip
                sign = s*(1-2*(np.bitwise_count(z & phase).astype(int) % 2))
            u = lookup[idx, dest]
            ok = u != 0
            r = abs(u)-1
            rr.append((offsets+r)[ok])
            vv.append((sign*np.sign(u)*np.sqrt(weights/weights[start+r]))[ok]/len(group))
        return np.concatenate(rr), np.concatenate(vv)

    row, val, ptr = [], [], [0]
    scale = []
    for cat in cats:
        for layer, group in cat:
            r, d = column(layer, group)
            row.append(r)
            val.append(d)
            ptr.append(ptr[-1]+len(r))
            scale.append(len(group))
    A = sparse.csc_matrix((np.concatenate(val), np.concatenate(row), ptr),
                          shape=(cuts[-1], len(scale)))
    A.sum_duplicates()
    A.eliminate_zeros()
    # Helmert contrasts enforce zero total changes in each orbit.
    B = np.zeros((len(scale), 2+len(scale)-len(cats)))
    i, j = 0, 2
    for k, cat in enumerate(cats):
        if k < 2:
            B[i:i+len(cat), k] = 1/len(cat)
        for r in range(1, len(cat)):
            B[i:i+r, j] = 1
            B[i+r, j] = -r
            j += 1
        i += len(cat)
    B[:, 2:] /= np.sqrt((B[:, 2:]**2 / np.array(scale)[:, None]).sum(axis=0))
    print(names, "variables", j-2, "sparse entries", A.nnz, flush=True)
    return names, cats, sizes, ends, cuts, A, sparse.csr_matrix(B)


def pair(q):
    return [q.numerator, q.denominator]


def search(job, data):
    lat, j, k = job
    names, cats, sizes, ends, cuts, A, B = data
    target = [j, k] if lat == KG else [3*(j+k)/8, 6*j/8]
    if names == ("halo",):
        target = [Q(3, 4), Q(0)]
    constant = -sum(target)/2 if lat == KG or names == ("halo",) else Q(0)
    unit = max(1., abs(float(k)))
    rhs = np.array(target, float)/unit

    def objective(x, temp):
        h = A @ (B @ np.r_[rhs, x])
        rho = np.zeros_like(h)
        total = float(constant)/unit
        for lo, hi in zip(ends, ends[1:]):
            blocks = []
            for b in range(lo, hi):
                H = h[cuts[b]:cuts[b+1]].reshape(sizes[b], sizes[b])
                e, u = linalg.eigh(H, subset_by_index=(0, 14), check_finite=False)
                blocks.append((e, u))
            base = min(e[0] for e, u in blocks)
            trace = 0.
            for b, (e, u) in enumerate(blocks, lo):
                m = np.searchsorted(e, base+25*temp)
                if m:
                    w = np.exp((base-e[:m])/temp)
                    trace += w.sum()
                    rho[cuts[b]:cuts[b+1]] = ((u[:, :m]*w) @ u[:, :m].T).ravel()
            rho[cuts[lo]:cuts[hi]] /= trace
            total += base-temp*np.log(trace)
        return -total, -(B.T @ (A.T @ rho))[2:]

    x = np.zeros(B.shape[1]-2)
    for t, it in [(0.001, 60), (0.00013, 110), (0.000017, 140),
                  (0.000002, 150), (0.00000025, 140)]:
        opt = optimize.minimize(objective, x, args=(t,), jac=True, method="L-BFGS-B",
                                options=dict(maxiter=it, ftol=1e-13, gtol=1e-9, maxcor=25))
        x = opt.x
        print(v.filename(job), t, opt.nfev, -unit*opt.fun, flush=True)
    weights = unit*v.D*(B @ np.r_[rhs, x])
    coeffs = []
    patches = [dict(name=name, sites=v.patch(name), terms=[]) for name in names]
    for h, cat in enumerate(cats):
        w = weights[len(coeffs):len(coeffs)+len(cat)]
        step = 16 if names == ("halo",) else 4
        c = step*np.rint(w/step).astype(np.int64)
        gap = int(v.D*target[h]) - sum(c) if h < 2 else -sum(c)
        if gap % step:
            raise ValueError("scale")
        while gap:
            d = step*int(np.sign(gap))
            c[np.argmax((w-c)*d)] += d
            gap -= d
        for (layer, group), value in zip(cat, c):
            if value:
                patches[layer]["terms"].append([int(value)//len(group), group[0]])
        coeffs.extend(c)
    H = A @ np.array(coeffs)
    for patch, lo, hi in zip(patches, ends, ends[1:]):
        mineig = min(linalg.eigvalsh(H[cuts[b]:cuts[b+1]].reshape(sizes[b], sizes[b]),
                                     subset_by_index=(0, 0))[0] for b in range(lo, hi))
        patch["floor"] = int(np.floor(mineig))-1
    if names == ("halo",):
        # Expand P=(I+XX+YY+ZZ)/2 and move its scalar part into the floor.
        patch = patches[0]
        table = defaultdict(int)
        for c, t in patch["terms"]:
            if c % (1 << len(t)):
                raise ValueError("nonintegral Pauli expansion")
            for matching in {v.image(KG, t, g) for g in v.sym("halo")}:
                for labels in product(range(-1, 3), repeat=len(t)):
                    term = tuple(sorted((i, a) for edge, a in zip(matching, labels)
                                        if a >= 0 for i in edge))
                    table[term] += c // (1 << len(t))
        shift = table.pop((), 0)
        patch["floor"] -= shift
        patch["terms"] = [[c, t] for t, c in sorted(table.items())
                          if c and t == min(v.image(KH, t, g) for g in v.sym("halo"))]
        return patches, int(v.D*constant) + shift
    return patches, int(v.D*constant)


def lower(job, data):
    if job[1:] == (1, -2):
        # Sites differ by the z-link vector up to sign.
        terms = [[(1-2*(a == 2))*3*v.D//8, ((0, a), (1, a))] for a in range(3)]
        patches = [dict(name="edge", sites=v.patch("edge"), terms=terms, floor=-3*v.D//8)]
        offset = 0
    else:
        patches, offset = search(job, data)
    for p in patches:
        table = {}
        for c, t in p["terms"]:
            for g in v.sym(p["name"]):
                table[v.image(job[0], t, g)] = c
        p["blocks"] = [v.record(m) for m in v.blocks(job[0], p["name"], table, p["floor"])]
    low = Q(offset+sum(p["floor"] for p in patches), v.D)
    print(v.filename(job), "proposal", float(low), flush=True)
    return dict(model=job[0], exchange=dict(zip(("J1", "J2") if job[0] == KG else ("J", "K"),
                                                map(pair, job[1:]))),
                scale=v.D, constant=offset, lower=pair(low), patches=patches)


def run_lower(indices):
    models = {}
    for i in indices:
        job = v.JOBS[i]
        mode = "af" if job == (KH, 1, 0) else job[0]
        if mode not in models:
            models[mode] = setup(mode)
        data = lower(job, models[mode])
        Path("work", v.filename(job)).write_text(json.dumps(data)+"\n")


def shapes(lat):
    if lat == KH:
        for lx, ly in [(4, 2), (8, 1)]:
            yield (lx, ly), [v.add(v.shift(lat, x+b, y-b), v.BASE[lat][b])
                             for x, y, b in product(range(lx), range(ly), range(2))]
        return
    seen = set()
    for u, w in product(range(1, 13, 2), repeat=2):
        def distance(p):
            return v.sq((6*p[0]-u, 6*p[1]-w))
        sites = [min((v.add(v.shift(lat, x+3*i, y+2*h), p)
                      for i, h in product((-1, 0, 1), repeat=2)), key=distance)
                 for x, y, p in product(range(3), range(2), v.BASE[lat])]
        bonds = [(sites.index(p), sites.index(q), k) for p in sites
                 for q, k in v.edges(lat, p) if q in sites]
        signature = tuple(sorted((sum(i in (a, b) and k == 0 for a,b,k in bonds),
                                  sum(i in (a, b) and k == 1 for a,b,k in bonds))
                                 for i in range(len(sites))))
        if signature not in seen:
            seen.add(signature)
            yield (3, 2), sites


def solve_tile(job, period, sites, parity):
    lat, j, k = job
    n = len(sites)
    lx, ly = period
    if lat == KG:
        states = np.array(v.bits(n, True))
    else:
        states = np.array([z for z in range(1 << n) if z.bit_count() % 2 == parity])
    size = len(states)
    indices = np.arange(size)
    rev = np.full(1 << n, -1)
    rev[states] = indices
    zz = np.stack([1-2*((states >> i) & 1) for i in range(n)]).astype(float)
    diagonal = np.zeros(size)
    outer = np.zeros((n, n))
    rows, cols, vals = [], [], []
    for i, p in enumerate(sites):
        for q, link in v.edges(lat, p):
            a, b, c = ([float((j, k)[link])]*3 if lat == KG else
                       [float(j+k*(link == axis)) for axis in range(3)])
            if q in sites:
                h = sites.index(q)
                sign = zz[i]*zz[h]
                diagonal += c*sign
                off = a-b*sign
                dest = rev[states ^ (1 << i) ^ (1 << h)]
                ok = off != 0
                rows.append(indices[ok])
                cols.append(dest[ok])
                vals.append(off[ok])
            elif lat == KH:
                x, y, t = v.cell(lat, q)
                h = next(h for h, site in enumerate(sites)
                         for l, m, r in [v.cell(lat, site)]
                         if (r, (l-x) % lx, (m-y) % ly) == (t, 0, 0))
                outer[i, h] += c
                outer[h, i] += c
    H = sparse.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                          shape=(size, size)).tocsr()
    vector = np.random.default_rng(39).normal(size=size)
    if lat == KG:
        half = size//2
        H = H[:half, :half] - H[:half, half:][:, ::-1]
        H.setdiag(diagonal[:half])
        eig, vec = sparse.linalg.eigsh(H, k=1, which="SA", v0=vector[:half], tol=1e-10)
        return eig[0]/(4*n), vec[:, 0]
    if k < -1 or (not j and k < 0):
        moment = np.array([(-1.)**v.cell(lat, p)[1] for p in sites])
        if ly == 1:
            moment = np.ones(n)
    else:
        moment = np.array([(-1.)**v.cell(lat, p)[2] for p in sites])
    result = (np.inf, None)
    for _ in range(16):
        field = outer @ moment
        H.setdiag(diagonal + field @ zz)
        e, vec = sparse.linalg.eigsh(H, k=1, which="SA", v0=vector, tol=1e-9)
        vector = vec[:, 0]
        new = zz @ (vector**2)
        energy = (e[0] - field @ new + 0.5*new @ outer @ new)/(4*n)
        if energy < result[0]:
            result = energy, vector
        if max(abs(new-moment)) < 1e-6:
            break
        moment = new
    return result


def trial(job):
    lat, j, k = job
    if job[1:] == (1, -2):
        return dict(period=[1, 2], sites=[list(v.add(v.shift(lat, 0, y), p))
                                         for y in range(2) for p in v.BASE[lat]],
                    parity=0, amplitudes=[0]*6+[1, 0])
    best = np.inf
    for period, s in shapes(lat):
        for parity in ([1] if lat == KG else [0, 1]):
            if period[1] == 1 and j and k < 0:
                continue
            e, vec = solve_tile(job, period, s, parity)
            if e < best:
                best = e
                amp = np.rint(vec*(10**7/max(abs(vec)))).astype(int).tolist()
                tile = dict(period=list(period), sites=list(map(list, s)), parity=parity, amplitudes=amp)
    return tile


def assemble(i):
    job = v.JOBS[i]
    filename = v.filename(job)
    obj = v.loads(Path("work", filename).read_bytes())
    tile = trial(job)
    a, b = v.tile_line(job[0], tile)
    upper = job[1]*a+job[2]*b
    print(filename, "tile", tile["period"], tile["parity"], float(upper), flush=True)
    obj.update(tile=tile, upper=pair(upper))
    v.ROOT.joinpath(filename).write_text(json.dumps(obj, separators=(",", ":"))+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", choices=("both", "lower", "tile"), default="both")
    parser.add_argument("index", type=int, nargs="*")
    args = parser.parse_args()
    indices = args.index or range(len(v.JOBS))
    Path("work").mkdir(exist_ok=True)
    v.ROOT.mkdir(exist_ok=True)
    if args.stage != "tile":
        run_lower(indices)
    if args.stage != "lower":
        for i in indices:
            assemble(i)
