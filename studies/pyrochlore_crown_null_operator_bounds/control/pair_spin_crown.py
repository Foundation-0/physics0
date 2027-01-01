#!/usr/bin/env python3
"""Independent floating-point control for the bonds-only crown.

With equal couplings from a ring spin to both outer spins of its tetrahedron, the total spin
T_i in {0,1} of each outer pair is conserved.  The 18-spin problem becomes a ring of six
spins 1/2 coupled to up to six spins 1.  This uses a different Hilbert space from either
verifier and no swap operators.  Requires NumPy and SciPy.
"""
import itertools, sys
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
D = 1; w = {}
for line in open(sys.argv[1]):
    t = line.split()
    if t[0] == "D": D = int(t[1])
    if t[0] == "b": w[int(t[1]), int(t[2])] = int(t[3])
a = w[0, 1]/D; b = (w[0, 6]+w[0, 12])/(2*D); d = w[6, 12]/D
def ops(s):
    m = np.arange(s, -s-1, -1); z = np.diag(m); p = np.diag(np.sqrt(s*(s+1)-m[1:]*(m[1:]+1)), 1); return z, p
def energy(T):
    spins = [.5]*6 + [1]*sum(T); dims = [int(2*s+1) for s in spins]
    pos = {}; k = 6
    for i, t in enumerate(T):
        if t: pos[i] = k; k += 1
    grids = np.indices(dims).reshape(len(dims), -1); m = sum(s-g for s, g in zip(spins, grids)); sel = np.flatnonzero(abs(m) < 1e-9)
    st = np.cumprod([1]+dims[::-1])[:-1][::-1]; inv = -np.ones(grids.shape[1], int); inv[sel] = np.arange(len(sel))
    g = grids[:, sel]; H = sp.csr_matrix((len(sel),)*2)
    def dot(i, j):
        zi = spins[i]-g[i]; zj = spins[j]-g[j]; R = sp.diags(zi*zj)
        for x, y in ((i, j), (j, i)):   # S+_x S-_y /2
            ok = (g[x] > 0) & (g[y] < dims[y]-1); c = np.flatnonzero(ok); mx = spins[x]-g[x, c]; my = spins[y]-g[y, c]
            v = .5*np.sqrt(spins[x]*(spins[x]+1)-mx*(mx+1))*np.sqrt(spins[y]*(spins[y]+1)-my*(my-1))
            R = R + sp.csr_matrix((v, (inv[sel[c]-st[x]+st[y]], c)), shape=(len(sel),)*2)
        return R
    for i in range(6):
        H = H + a*dot(i, (i+1) % 6)
        if T[i]: H = H + b*(dot(i, pos[i]) + dot((i+1) % 6, pos[i]))
    e0 = d*sum(.25 if t else -.75 for t in T)
    return e0 + (np.linalg.eigvalsh(H.toarray())[0] if len(sel) < 60 else sl.eigsh(H.tocsr(), k=1, which="SA", tol=1e-11)[0][0])
seen = {}
for T in itertools.product((0, 1), repeat=6):
    c = min(min(T[i:]+T[:i], T[i:][::-1]+T[:i][::-1]) for i in range(6))
    if c not in seen: seen[c] = energy(c)
for T, e in sorted(seen.items(), key=lambda x: x[1]): print("pair spins", "".join(map(str, T)), f"{e:.9f}")
print(f"minimum {min(seen.values()):.9f} per lattice spin")
