"""Optional numerical search. All proposed data are rechecked independently."""

import os
from pathlib import Path

os.environ["CUDA_VISIBLE_DEVICES"] = ""
for env in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[env] = "1"
import time
import numpy as np
from scipy import sparse, optimize, linalg
import verify_spin_liquids_lti as V
from collections import defaultdict
from itertools import combinations
from fractions import Fraction as Q


def families(lat, sites, perms, cutoff, layer):
    cats = defaultdict(list)
    for size in (2, 4):
        for ids in combinations(range(len(sites)), size):
            if size == 4:
                coords = [sites[i] for i in ids]

                def d(a, b):
                    x, y = a[0] - b[0], a[1] - b[1]
                    return x * x + y * y + (x * y if lat == "tri" else 0)

                if max(d(a, b) for a, b in combinations(coords, 2)) > cutoff:
                    continue
            for j in range(1, size):
                term = ((ids[0], ids[j]),)
                if size == 4:
                    term += (tuple(i for i in ids[1:] if i != ids[j]),)
                group = sorted(set(V.image_term(term, p) for p in perms))
                if term != group[0]:
                    continue
                key = V.orbit(lat, [[(sites[i]), sites[k]] for i, k in term])
                cats[key].append((layer, group))
    target = [
        V.orbit(lat, [(a, b)])
        for a, b, i in V.bonds(lat, 0, 0)
        if (a, b) in [((0, 0), (1, 0)), ((0, 0), (1, 1))]
    ]
    return cats, target


def setup(lat, cutoff, count=1):
    """Use signed spatial and spin reversal orbits to tabulate the linear map."""
    sites = [V.patch(lat, k) for k in range(count)]
    perms = [V.spatial(lat, s) for s in sites]
    cats = defaultdict(list)
    allsecs = []
    breaks = [0]
    for k in range(count):
        c, target = families(lat, sites[k], perms[k], cutoff, k)
        for t, v in c.items():
            cats[t].extend(v)
        allsecs.extend(V.sectors(perms[k]))
        breaks.append(len(allsecs))
    cats = [cats[t] for t in target] + [
        v for k, v in cats.items() if len(v) > 1 and k not in target
    ]

    print(lat, len(sites), "classes", len(cats), "vars", sum(len(g) - 1 for g in cats), flush=True)
    sectors = allsecs
    sizes = [len(x[1]) for x in sectors]
    print(sizes, flush=True)
    reps = np.concatenate([np.array(x[1], np.int32) for x in sectors])
    offset = np.cumsum([0] + [k * k for k in sizes])
    loc = np.concatenate([offset[i] + np.arange(k) * k for i, k in enumerate(sizes)]).astype(
        np.int32
    )
    lookup = np.array(
        [[m.get(z, 0) for z in range(1 << len(sites[0]))] for m, _, _ in sectors], np.int32
    )
    idx = np.repeat(np.arange(len(sizes)), sizes)
    diag = np.concatenate([np.array(x[2]) for x in sectors])
    start = np.repeat(np.cumsum([0] + sizes[:-1]), sizes)

    def sparse_op(layer, group):
        rr = []
        dd = []
        for term in group:
            z = reps.copy()
            for i, j in term:
                z ^= (((z >> i) ^ (z >> j)) & 1) * ((1 << i) | (1 << j))
            row = lookup[idx, z]
            r = abs(row) - 1
            ok = (row != 0) & (idx >= breaks[layer]) & (idx < breaks[layer + 1])
            rr.append((loc + r)[ok])
            dd.append((np.sign(row) * np.sqrt(diag / diag[start + r]))[ok] / len(group))
        return np.concatenate(rr), np.concatenate(dd)

    rows, vals, ptr = [], [], [0]
    for cat in cats:
        for group in cat:
            r, d = sparse_op(*group)
            rows.append(r)
            vals.append(d)
            ptr.append(ptr[-1] + len(r))
    A = sparse.csc_matrix(
        (np.concatenate(vals), np.concatenate(rows), ptr), shape=(offset[-1], len(rows))
    )
    del rows, vals
    A.sum_duplicates()
    A.eliminate_zeros()
    # Orthonormal differences inside each plane orbit.
    B = np.zeros((A.shape[1], A.shape[1] - len(cats) + 2))
    i = 0
    j = 2
    for k, cat in enumerate(cats):
        m = len(cat)
        if k < 2:
            B[i : i + m, k] = 1 / m
        for r in range(1, m):
            B[i : i + r, j] = 1 / (r * (r + 1)) ** 0.5
            B[i + r, j] = -r * B[i, j]
            j += 1
        i += m
    scale = np.sqrt([len(g) for c in cats for layer, g in c])
    C = B[:, 2:]
    C /= np.sqrt(((C / scale[:, None]) ** 2).sum(axis=0))
    print("ops", A.shape, A.nnz, flush=True)
    return sites, perms, cats, A, B, sizes, offset, breaks


def search(lat, data, q, initial, phases):
    sites, perms, cats, A, B, sizes, offset, breaks = data
    """Search a truncated soft minimum. Only the later exact tests are proofs."""
    weights = [q, 0.25] if lat == "ss" else [1.5, 1.5 * q]
    shift = -sum(weights) / 2
    x = np.zeros(B.shape[1] - 2) if initial is None else initial

    def objective(x, temperature):
        w = B @ np.r_[weights, x]
        H = A @ w
        decomp = []
        for i, k in enumerate(sizes):
            h = H[offset[i] : offset[i + 1]].reshape(k, k)
            vals, vecs = linalg.eigh(
                h,
                subset_by_index=[0, min(12, k - 1)],
                check_finite=False,
                overwrite_a=True,
                driver="evr",
            )
            decomp.append((vals, vecs))
        grad = np.zeros_like(H)
        cost = shift
        for a, b in zip(breaks, breaks[1:]):
            low = min(e[0] for e, V in decomp[a:b])
            total = 0.0
            for i in range(a, b):
                e, U = decomp[i]
                m = np.searchsorted(e, low + 22 * temperature)
                if m == 0:
                    continue
                p = np.exp((low - e[:m]) / temperature)
                total += sum(p)
                grad[offset[i] : offset[i + 1]] = ((U[:, :m] * p) @ U[:, :m].T).ravel()
            grad[offset[a] : offset[b]] /= total
            cost += low - temperature * np.log(total)
        return -cost, -B[:, 2:].T @ (A.T @ grad)

    for t, it in phases:
        start = time.monotonic()
        res = optimize.minimize(
            objective,
            x,
            args=(t,),
            method="L-BFGS-B",
            jac=True,
            options={"ftol": 1e-12, "gtol": 1e-8, "maxiter": it, "maxcor": 18},
        )
        x = res.x
        print(lat, q, t, res.nfev, -res.fun, time.monotonic() - start, flush=True)
    return x, B @ np.r_[weights, x]


def propose(lat, data, q, w):
    sites, perms, cats, A, B, sizes, offset, breaks = data
    # Round a group total to multiples of four and repair each plane orbit.
    D = 10**7
    target = [q, Q(1, 4)] if lat == "ss" else [Q(3, 2), Q(3, 2) * q]
    identity = -sum(target) / 2
    terms = [[] for s in sites]
    rounded = []
    i = 0
    for k, cat in enumerate(cats):
        z = np.array([int(round(t * D / 4)) * 4 for t in w[i : i + len(cat)]])
        goal = int((target[k] if k < 2 else 0) * D)
        delta = goal - sum(z)
        while delta:
            sign = 1 if delta > 0 else -1
            j = np.argmin(sign * (z - w[i : i + len(cat)] * D))
            z[j] += 4 * sign
            delta -= 4 * sign
        for (layer, g), val in zip(cat, z):
            if val:
                terms[layer].append([int(val) // len(g), g[0]])
        rounded.extend(z)
        i += len(cat)
    H = A @ np.array(rounded)
    lower = []
    for k, (a, b) in enumerate(zip(breaks, breaks[1:])):
        low = min(
            linalg.eigh(
                H[offset[i] : offset[i + 1]].reshape(sizes[i], sizes[i]),
                eigvals_only=True,
                subset_by_index=(0, 0),
            )[0]
            for i in range(a, b)
        )
        lower.append(
            dict(
                sites=sites[k], permutations=perms[k], terms=terms[k], floor=int(np.floor(low)) - 1
            )
        )
    bound = identity + Q(sum(z["floor"] for z in lower), D)
    print(lat, q, "integer proposal", float(bound), flush=True)
    return dict(
        denominator=D,
        identity=int(identity * D),
        patches=lower,
        e_lb=[bound.numerator, bound.denominator],
    )


def control():
    # Central SS filled square. Average its two triangles.
    s = V.patch("ss")
    perms = V.spatial("ss", s)

    def term(x, y):
        return min(V.image_term(((s.index(x), s.index(y)),), p) for p in perms)

    t = [[2500000, term((1, 2), (2, 1))], [1250000, term((1, 2), (1, 1))]]
    return dict(
        denominator=10**7,
        identity=-3750000,
        e_lb=[-3, 8],
        patches=[dict(sites=s, permutations=perms, terms=t, floor=0)],
    )


def dimer():
    # Complement pairs in increasing mask order for two product singlets.
    return dict(lx=2, ly=2, sites=[[0, 0], [1, 1], [2, 1], [1, 2]], amplitudes=[0, 1, -1])


def trial(lat, s, coupling):
    # The period rectangle can have a different set of representatives.
    states = np.array(V.masks(16))
    index = np.zeros(1 << 16, dtype=int)
    index[states] = np.arange(len(states))
    size = len(states)
    I = np.arange(size)
    H = sparse.csr_matrix((size, size))
    for x in range(min(x for x, y in s) - 1, max(x for x, y in s) + 1):
        for y in range(min(y for x, y in s) - 1, max(y for x, y in s) + 1):
            for a, b, k in V.bonds(lat, x, y):
                if a not in s or b not in s:
                    continue
                i, j = s.index(a), s.index(b)
                dest = states ^ ((((states >> i) ^ (states >> j)) & 1) * ((1 << i) | (1 << j)))
                H += sparse.csr_matrix(
                    (np.full(size, float(coupling[k]) / 2), (I, index[dest])), shape=(size, size)
                )
    h = size // 2
    block = H[:h, :h] + H[:h, h:][:, ::-1]
    vec = sparse.linalg.eigsh(
        block, k=1, which="SA", tol=1e-12, v0=np.random.default_rng(53).normal(size=h)
    )[1][:, 0]
    amp = np.rint(vec * (10**7 / np.max(np.abs(vec)))).astype(int).tolist()
    return dict(lx=4, ly=4, sites=[list(p) for p in s], amplitudes=amp)


def assemble(job, obj):
    lat, a, b = job
    q = Q(a, b)
    obj = V.loads(V.json.dumps(obj))
    for k, p in enumerate(obj["patches"]):
        p["blocks"] = [{"size": 1, "sha256": "0" * 64} for _ in range(2 * len(p["permutations"]))]
        parsed = V.parse_patch(lat, k, p)
        p["blocks"] = [V.descriptor(M) for M in V.blocks(parsed)]
    cp = V.couplings(lat, q)
    coup = tuple(V.fraction(t) for t in cp.values())
    if lat == "ss":
        tiles = [dimer()]
        if q > Q(1, 2):
            for off in (0, 1):
                tiles.append(trial(lat, [(x + off, y) for x in range(4) for y in range(4)], coup))
    else:
        tiles = [
            trial(lat, [(x - shift[y], y) for x in range(4) for y in range(4)], coup)
            for shift in ((0, 0, 0, 0), (0, 0, 1, 1), (0, 1, 1, 2), (0, 1, 2, 3))
        ]
    high, tile = min(((V.tile_energy(lat, t, coup), t) for t in tiles), key=lambda z: z[0])
    obj.update(lattice=lat, couplings=cp, tile=tile, e_ub=[high.numerator, high.denominator])
    destination = Path("generated")
    destination.mkdir(exist_ok=True)
    (destination / V.filename(job)).write_text(V.json.dumps(obj, separators=(",", ":")) + "\n")
    print(V.filename(job), float(V.fraction(obj["e_lb"])), float(high), tile["lx"], flush=True)


def generate(lat, points):
    data = setup(lat, 7 if lat == "tri" else 10, 1 if lat == "tri" else 2)
    x = None
    for q in points:
        phases = (
            [(0.00065, 48), (0.000075, 75), (0.000007, 115), (0.0000008, 100)]
            if x is None
            else [(0.00014, 45), (0.000018, 65), (0.000002, 100), (0.0000004, 60)]
        )
        x, w = search(lat, data, float(q), x, phases)
        result = propose(lat, data, q, w)
        assemble((lat, q.numerator, q.denominator), result)


if __name__ == "__main__":
    assemble(("ss", 1, 2), control())
    for lat, indices in [
        ("tri", [0, 1, 2]),
        ("tri", [3, 4, 5]),
        ("ss", [1, 2, 3, 4]),
        ("ss", [7, 6, 5]),
    ]:
        generate(lat, [Q(*V.GRID[lat][i]) for i in indices])
