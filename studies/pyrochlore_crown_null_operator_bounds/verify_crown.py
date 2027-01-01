#!/usr/bin/env python3
"""Exact verifier for ground-energy lower bounds of the pyrochlore S=1/2 Heisenberg model.

Certificate: an 18-site operator K = sum w_ij S_i.S_j + sum u_ijkl P_ij P_kl  (P = swap) and L.
Checks, all in integer arithmetic:
  1. sites lie on the pyrochlore lattice and are distinct;
  2. averaging K over the 48 point operations and all translations gives H exactly
     (every nearest-neighbour bond once, every other pair and every pair-of-pairs zero);
  3. K commutes with the D3d site group of the cluster and with spin flip;
  4. integer symmetry-adapted vectors span the whole S^z=0 space;
  5. each block of 4D(K - L) is positive definite: integer C with G 2^(2j) - C C^T exactly
     computed and strictly diagonally dominant. Floating point only PROPOSES C.
NumPy is used for array storage and for products of integers that are proved < 2^53.
"""
import sys, itertools, math
from collections import defaultdict
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

class Reject(Exception): pass
def need(c, m):
    if not c: raise Reject(m)

def read_cert(path):
    sites, two, four, D, L = [], {}, {}, None, None
    with open(path, encoding="ascii") as f:
        for ln, line in enumerate(f, 1):
            t = line.split()
            if not t or t[0] == "#": continue
            try: v = [int(x) for x in t[1:]]
            except ValueError: raise Reject(f"parse: line {ln}")
            need(all(abs(x) < 2**40 for x in v), "parse: oversized integer")
            if t[0] == "D" and len(v) == 1: need(D is None, "parse: duplicate D"); D = v[0]
            elif t[0] == "L" and len(v) == 1: need(L is None, "parse: duplicate L"); L = v[0]
            elif t[0] == "site" and len(v) == 4: need(v[0] == len(sites), "parse: site order"); sites.append(tuple(v[1:]))
            elif t[0] == "b" and len(v) == 3:
                k = (v[0], v[1]); need(0 <= k[0] < k[1] and k not in two, "parse: bond key"); two[k] = v[2]
            elif t[0] == "q" and len(v) == 5:
                k = ((v[0], v[1]), (v[2], v[3]))
                need(0 <= v[0] < v[1] and 0 <= v[2] < v[3] and k[0] < k[1] and len(set(v[:4])) == 4 and k not in four, "parse: quad key")
                four[k] = v[4]
            else: raise Reject(f"parse: line {ln}")
    need(D is not None and L is not None and D > 0, "parse: missing D or L")
    need(len(sites) % 2 == 0 and 2 <= len(sites) <= 20, "parse: site count")
    for k in two: need(k[1] < len(sites), "parse: index")
    for k in four: need(max(k[0][1], k[1][1]) < len(sites), "parse: index")
    return sites, two, four, D, L

# ---------- lattice ----------
TET = [(0,0,0),(0,1,1),(1,0,1),(1,1,0)]
BASIS = {tuple((2*a[k]+b[k]) % 4 for k in range(3)) for a in TET for b in TET}
def onlat(p): return tuple(x % 4 for x in p) in BASIS
def dist2(p, q): return sum((x-y)**2 for x, y in zip(p, q))
def cell(p):
    for b in TET:
        q = [x-y for x, y in zip(p, b)]
        if all(x % 2 == 0 for x in q) and sum(q) % 4 == 0: return q
    raise Reject("lattice: site without cell")
def point_ops():
    out = []
    for pm in itertools.permutations(range(3)):
        for sg in itertools.product((1,-1), repeat=3):
            hit = [s for s in itertools.product(range(4), repeat=3)
                   if all(onlat([sg[k]*b[pm[k]]+s[k] for k in range(3)]) for b in BASIS)]
            need(len(hit) == 4, "lattice: point operation"); out.append((pm, sg, hit[0]))
    return out
def act(g, p): return tuple(g[1][k]*p[g[0][k]]+g[2][k] for k in range(3))
def key(groups):
    best = None
    for c in groups:
        for p in c:
            t = cell(p)
            k = tuple(sorted(tuple(sorted(tuple(x-y for x, y in zip(q, t)) for q in d)) for d in groups))
            if best is None or k < best: best = k
    return best

def check_cover(sites, two, four, D):
    need(len(set(sites)) == len(sites) and all(onlat(p) for p in sites), "lattice: sites")
    ops = point_ops(); need(len(ops) == 48, "lattice: point group order")
    acc = defaultdict(int)
    for g in ops:
        im = [act(g, p) for p in sites]
        for (i, j), w in two.items(): acc[key(((im[i], im[j]),))] += w
        for (a, b), u in four.items(): acc[key(((im[a[0]], im[a[1]]), (im[b[0]], im[b[1]])))] += u
    want = set()
    for b in TET:
        for d in itertools.product((-1,0,1), repeat=3):
            if sum(map(abs, d)) == 2:
                q = tuple(x+y for x, y in zip(b, d))
                if onlat(q): want.add(key(((b, q),)))
    need(len(want) == 12, "lattice: bond classes")
    for k in want: need(acc.pop(k, 0) * 4 == 48 * D, "cover: nearest-neighbour bond coefficient")
    for k, v in acc.items(): need(v == 0, "cover: nonzero residual operator")
    return ops, len(acc)

# ---------- symmetry ----------
def cluster_group(sites, ops):
    ix = {p: i for i, p in enumerate(sites)}; G = set()
    for g in ops:
        q0 = act(g, sites[0])
        for q in sites:
            t = [x-y for x, y in zip(q, q0)]
            if any(x % 2 for x in t) or sum(t) % 4: continue
            im = [tuple(x+y for x, y in zip(act(g, p), t)) for p in sites]
            if all(p in ix for p in im): G.add(tuple(ix[p] for p in im))
    return sorted(G)
def comp(a, b): return tuple(a[x] for x in b)
def order(g):
    e = tuple(range(len(g))); k, h = 1, g
    while h != e: h = comp(h, g); k += 1
    return k

def sp2(a): return tuple(sorted(a))
def check_invariance(G, two, four):
    for g in G:
        for (i, j), w in two.items(): need(two.get(sp2((g[i], g[j]))) == w, "symmetry: bond weights")
        for (a, b), u in four.items():
            k = tuple(sorted((sp2((g[a[0]], g[a[1]])), sp2((g[b[0]], g[b[1]])))))
            need(four.get(k) == u, "symmetry: quad weights")

def setup(sites, two, four, D, L):
    import scipy.sparse as sp
    n = len(sites); allm = np.arange(1 << n, dtype=np.int64)
    pc = sum(((allm >> b) & 1) for b in range(n)); B = allm[pc == n//2]; N = len(B)
    ix = np.full(1 << n, -1, dtype=np.int64); ix[B] = np.arange(N)
    return n, B, N, ix

def perm_index(B, ix, g):
    r = np.zeros_like(B)
    for i, j in enumerate(g): r |= ((B >> i) & 1) << j
    return ix[r]
def swap_index(B, ix, p):
    d = ((B >> p[0]) ^ (B >> p[1])) & 1
    return ix[B ^ (d << p[0]) ^ (d << p[1])]

def blocks(G, B, N, ix, n):
    """integer symmetry-adapted vectors. G ~ D3 x Z2 (D3d). Returns [(name, multiplicity, csc int64)]."""
    import scipy.sparse as sp
    e = tuple(range(n)); need(len(G) == 12, "group: order 12 expected")
    need({comp(a, b) for a in G for b in G} == set(G), "group: closure")
    cen = [g for g in G if order(g) == 2 and all(comp(g, h) == comp(h, g) for h in G)]
    c3 = [g for g in G if order(g) == 3]; need(len(cen) == 1 and len(c3) == 2, "group: not D3d")
    z, c = cen[0], c3[0]; s = [g for g in G if order(g) == 2 and g != z][0]
    need(comp(comp(s, c), s) == comp(c, c), "group: reflection must invert C3")
    full = (1 << n) - 1; flip = ix[full ^ B]
    H = {}   # 24 elements: label (rot, refl, central, flip) -> state index map
    cc = [e, c, comp(c, c)]
    for a in range(3):
        for b in range(2):
            for d in range(2):
                g = cc[a]; g = comp(g, s) if b else g; g = comp(g, z) if d else g
                m = perm_index(B, ix, g); H[a,b,d,0] = m; H[a,b,d,1] = m[flip]
    need(len(set(tuple(x[:200]) for x in H.values())) == 24 or n < 10, "group: action not faithful")
    ims = np.array(list(H.values())); lab = list(H); rep = ims.min(0); reps = np.flatnonzero(rep == np.arange(N))
    out = []; total = 0
    for sb, sd, sf in itertools.product((1,-1), repeat=3):
        for kind in ("A", "E"):
            if kind == "E" and sb == -1: continue   # equivalent partner row
            R, C, V, k = [], [], [], 0
            # E row: image of (2 - c - c^2), then reflected symmetrisation; second vector seeds from c*rep
            seeds = [reps] if kind == "A" else [reps, H[1,0,0,0][reps]]
            vecs = []
            for sd_ in seeds:
                rr, vv = [], []
                for (a,b,d,f), m in H.items():
                    w = (sb if b else 1)*(sd if d else 1)*(sf if f else 1)
                    if kind == "A": rr.append(m[sd_]); vv.append(np.full(len(reps), w))
                    else:  # left factor must project: order of action is rot*refl; (1+s)(2-c-c2) = sum coefficient
                        # element c^a s^b ; coefficient of class function-free projector (1+sb s)(2-c-c^2)
                        # s^b c^a = c^{-a} s^b  for b=1
                        w2 = w*(2 if a == 0 else -1)
                        rr.append(m[sd_]); vv.append(np.full(len(reps), w2))
                M = sp.csc_matrix((np.concatenate(vv).astype(np.int64), (np.concatenate(rr), np.tile(np.arange(len(reps)), 24))), shape=(N, len(reps)))
                M.sum_duplicates(); M.eliminate_zeros(); vecs.append(M)
            if kind == "A":
                keep = np.flatnonzero(np.diff(vecs[0].indptr)); W = vecs[0][:, keep]
            else:
                # keep a locally independent subset; each orbit contributes rank 0, 1 or 2
                a, b = vecs
                aa = np.asarray(a.multiply(a).sum(0)).ravel(); bb = np.asarray(b.multiply(b).sum(0)).ravel(); ab = np.asarray(a.multiply(b).sum(0)).ravel()
                det = aa*bb-ab*ab
                ia = np.flatnonzero(aa > 0); ib = np.flatnonzero(((aa == 0) & (bb > 0)) | (det > 0))
                W = sp.hstack([a[:, ia], b[:, ib]]).tocsc()
            # exact symmetry of the vectors under the generators that define the row
            for lab_, sg in (((0,1,0,0), sb), ((0,0,1,0), sd), ((0,0,0,1), sf)):
                Q = W.tocsr()[H[lab_]]; need(abs(Q - sg*W.tocsr()).nnz == 0, "basis: wrong parity")
            X = W.tocsr(); Y = X[H[1,0,0,0]]; Z = X[H[2,0,0,0]]
            need(abs(X-Y).nnz == 0 if kind == "A" else abs(X+Y+Z).nnz == 0, "basis: wrong C3 type")
            # Gram: block diagonal with blocks of size <= 2, positive determinant -> independent
            Gm = (W.T @ W).tocsr(); dg = Gm.diagonal(); need((dg > 0).all(), "basis: zero vector")
            O = Gm - sp.diags(dg, dtype=np.int64, format="csr"); O.eliminate_zeros(); O = O.tocoo()
            need(np.bincount(O.row, minlength=len(dg)).max(initial=0) <= 1 and (O.data.astype(object)**2 < dg[O.row].astype(object)*dg[O.col]).all(), "basis: dependent vectors")
            mult = 1 if kind == "A" else 2; total += mult*W.shape[1]
            out.append((f"{kind} refl={sb:+d} cen={sd:+d} flip={sf:+d}", mult, W))
    need(total == N, "basis: does not span the S^z=0 space")
    return out

def block_matrix(W, two, four, D, L, B, ix):
    """W^T [4D(K-L)] W with int64 entries; magnitude guarded."""
    X = W.tocsr(); Wt = X.T.tocsr(); d = X.shape[1]
    wmax = int(abs(X.data).max()); cmax = int(np.diff(W.indptr).max())
    tot = sum(2*abs(w) for w in two.values())+sum(4*abs(u) for u in four.values())+sum(abs(w) for w in two.values())+4*abs(L)
    need(tot*wmax*wmax*cmax*2 < 2**62, "overflow guard")
    M = np.zeros((d, d), dtype=np.int64); sw = {}
    def S(p):
        if p not in sw: sw[p] = swap_index(B, ix, p)
        return sw[p]
    const = -4*L - sum(two.values())
    import scipy.sparse as sp
    M = (const*(Wt @ X)).toarray()
    jobs = [(2*w, p, None) for p, w in two.items() if w] + [(4*u, a, b) for (a, b), u in four.items() if u]
    coo = X.tocoo(); N = X.shape[0]
    for k in range(0, len(jobs), 150):      # X[pi] has entry (i, j) iff X has (pi(i), j); swaps are involutions
        rr, cc, vv = [], [], []
        for w, p, q in jobs[k:k+150]:
            r = S(p)[coo.row]
            if q is not None: r = S(q)[r]   # row of P_q P_p X = P_p P_q X (disjoint swaps commute)
            rr.append(r); cc.append(coo.col); vv.append(w*coo.data)
        part = sp.csr_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))), shape=(N, d))
        M += (Wt @ part).toarray()
    need(M.dtype == np.int64, "dtype"); need((M == M.T).all(), "block: not symmetric")
    return M

def posdef(M):
    """Exact proof that the integer matrix M is positive definite."""
    d = len(M); A = M.astype(np.float64)      # proposal only
    mx = int(abs(M).max()); need(mx < 2**45, "entry range")
    j = 39 - (mx.bit_length() + 1)//2        # entries of C stay below 2^40
    try: F = np.linalg.cholesky(A - 2048.0*np.eye(d))
    except np.linalg.LinAlgError: return False, None
    Cm = np.rint(np.tril(F)*2.0**j); cm = float(abs(Cm).max()); need(cm < 2**40, "cholesky range")
    C = Cm.astype(np.int64); hi = (C + (1 << 19)) >> 20; lo = C - (hi << 20)
    need(int(abs(hi).max()) <= 2**20 and int(abs(lo).max()) <= 2**19 and d <= 2**12, "split range")
    h = hi.astype(np.float64); l = lo.astype(np.float64)     # products of sums <= 2^12*2^40 < 2^53: exact
    HH = h@h.T; HL = h@l.T; LL = l@l.T; HL = HL + HL.T
    # R = M*4^j - (HH*2^40 + HL*2^20 + LL).  Exact modulo 2^64, and |R| located by a float estimate.
    with np.errstate(over="ignore"):
        R = (M.astype(np.uint64) * np.uint64(pow(4, j, 2**64)) - (HH.astype(np.int64).astype(np.uint64) << np.uint64(40))
             - (HL.astype(np.int64).astype(np.uint64) << np.uint64(20)) - LL.astype(np.int64).astype(np.uint64)).astype(np.int64)
    est = M*4.0**j - HH*2.0**40 - HL*2.0**20 - LL
    bound = (float(mx)*4.0**j + abs(HH).max()*2.0**40 + abs(HL).max()*2.0**20 + abs(LL).max())*2.0**-49
    need(bound < 2**61 and abs(est).max() < 2**61, "residual range")
    off = [int(x) for x in _rowabs(R)]; dg = np.diag(R)
    slack = min(2*int(dg[i]) - off[i] if dg[i] > 0 else -1 for i in range(d))   # diag - sum_{offdiag}
    return slack > 0, slack
def _rowabs(R):
    a = np.abs(R); hi = (a >> 30).sum(1); lo = (a & ((1 << 30)-1)).sum(1)
    return [(int(x) << 30) + int(y) for x, y in zip(hi, lo)]

def _one(q):
    bl, two, four, D, L, B, ix = _JOB
    try: ok, _ = posdef(block_matrix(bl[q][2], two, four, D, L, B, ix))
    except Reject as e: return q, str(e)
    return q, None if ok else f"psd: block {bl[q][0]}"

def verify(path, log=print, cover_only=False, only=None, procs=4):
    sites, two, four, D, L = read_cert(path); n = len(sites)
    ops, nzero = check_cover(sites, two, four, D)
    log(f"cover: 12 bond classes equal 1; {nzero} other operator classes cancel")
    G = cluster_group(sites, ops); check_invariance(G, two, four); log(f"cluster group order {len(G)}; K invariant")
    if cover_only: return L, D
    n, B, N, ix = setup(sites, two, four, D, L)
    bl = blocks(G, B, N, ix, n); log(f"S^z=0 dimension {N} = " + "+".join(f"{m}*{W.shape[1]}" for _, m, W in bl))
    global _JOB; _JOB = (bl, two, four, D, L, B, ix)
    qs = [q for q in range(len(bl)) if only is None or q in only]
    import multiprocessing as mp
    with mp.get_context("fork").Pool(min(procs, len(qs))) as pool:
        for q, err in pool.imap(_one, qs, chunksize=1):
            need(err is None, err); log(f"PD {bl[q][0]} dim {bl[q][2].shape[1]}")
    return L, D

if __name__ == "__main__":
    rc = 0
    for p in sys.argv[1:]:
        try:
            L, D = verify(p); g = math.gcd(L, D); print(f"PASS {p.split('/')[-1]}: e0 >= {L//g}/{D//g} = {L/D:.10f}", flush=True)
        except Reject as e: print(f"REJECT {p.split('/')[-1]}: {e}", flush=True); rc = 1
    sys.exit(rc)
