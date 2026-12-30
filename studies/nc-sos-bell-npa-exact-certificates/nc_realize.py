"""nc_realize.py -- UNTRUSTED construction of exact Gaussian-rational finite-dimensional realizations.

Numerics (numpy/scipy) locate a near-optimal realization; it is then rationalised EXACTLY:
  * every local measurement basis is rounded to Q(i)^d and Gram-Schmidt-orthogonalised without
    normalisation, so P_a = u_a u_a^dagger / (u_a^dagger u_a) are exact orthogonal projectors summing to 1;
  * involutions are X = sum_a s_a P_a with s_a = +-1;
  * the state is rho = w w^dagger / (w^dagger w) for a Gaussian-rational w (no square roots needed).
The verifier re-checks every property from scratch."""
import os
import sys
from fractions import Fraction

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import scipy.linalg as sla  # noqa: E402
import scipy.optimize as sopt  # noqa: E402
import verify_nc_sos_bell as V  # noqa: E402

F0, F1 = Fraction(0), Fraction(1)


# ------------------------------------------------------------------ exact Q(i) vectors / matrices
def cvec_round(v, D):
    return [(Fraction(int(round(x.real * D)), D), Fraction(int(round(x.imag * D)), D)) for x in v]


def cinner(u, v):
    """<u|v> = sum conj(u_i) v_i"""
    r, i = F0, F0
    for (a, b), (c, d) in zip(u, v):
        r += a * c + b * d
        i += a * d - b * c
    return (r, i)


def cscale_sub(v, coef, u):
    """v - coef*u, coef complex (cr, ci)"""
    cr, ci = coef
    return [(a - (cr * c - ci * d), b - (cr * d + ci * c)) for (a, b), (c, d) in zip(v, u)]


def gram_schmidt(vecs):
    out = []
    for v in vecs:
        w = list(v)
        for u in out:
            num = cinner(u, w)
            den = cinner(u, u)[0]
            w = cscale_sub(w, (num[0] / den, num[1] / den), u)
        if cinner(w, w)[0] == 0:
            raise ValueError("degenerate Gram-Schmidt")
        out.append(w)
    return out


def outer_proj(u):
    """u u^dagger / (u^dagger u) as (re, im) Fraction matrices."""
    n = cinner(u, u)[0]
    d = len(u)
    R = [[F0] * d for _ in range(d)]
    I = [[F0] * d for _ in range(d)]
    for i in range(d):
        a, b = u[i]
        for j in range(d):
            c, e = u[j]
            # u_i conj(u_j)
            R[i][j] = (a * c + b * e) / n
            I[i][j] = (b * c - a * e) / n
    return (R, I)


def cm_lin(terms, d):
    R = [[F0] * d for _ in range(d)]
    I = [[F0] * d for _ in range(d)]
    for c, (Mr, Mi) in terms:
        c = Fraction(c)
        for i in range(d):
            for j in range(d):
                if Mr[i][j]:
                    R[i][j] += c * Mr[i][j]
                if Mi[i][j]:
                    I[i][j] += c * Mi[i][j]
    return (R, I)


def cm_kron(X, Y):
    xr, xi = X
    yr, yi = Y
    n, m = len(xr), len(yr)
    R = [[F0] * (n * m) for _ in range(n * m)]
    I = [[F0] * (n * m) for _ in range(n * m)]
    for i in range(n):
        for j in range(n):
            a, b = xr[i][j], xi[i][j]
            if not (a or b):
                continue
            for k in range(m):
                for l in range(m):
                    c, e = yr[k][l], yi[k][l]
                    if c or e:
                        R[i * m + k][j * m + l] = a * c - b * e
                        I[i * m + k][j * m + l] = a * e + b * c
    return (R, I)


def cm_to_np(X):
    R, I = X
    return np.array([[float(x) for x in r] for r in R]) + 1j * np.array([[float(x) for x in r] for r in I])


def cm_json(X):
    R, I = X
    return {"re": [[V.rstr(x) for x in r] for r in R], "im": [[V.rstr(x) for x in r] for r in I]}


def rho_from_vec(w):
    return outer_proj(w)


def cm_direct_sum(X, Y):
    n, m = len(X[0]), len(Y[0])
    R = [[F0] * (n + m) for _ in range(n + m)]
    I = [[F0] * (n + m) for _ in range(n + m)]
    for i in range(n):
        for j in range(n):
            R[i][j], I[i][j] = X[0][i][j], X[1][i][j]
    for i in range(m):
        for j in range(m):
            R[n + i][n + j], I[n + i][n + j] = Y[0][i][j], Y[1][i][j]
    return (R, I)


def cm_scale(X, c):
    c = Fraction(c)
    return ([[c * x for x in r] for r in X[0]], [[c * x for x in r] for r in X[1]])


# ------------------------------------------------------------------ exact evaluation
def exact_value(prob, ops, rho, poly=None):
    """ops: dict letter-name -> exact matrix.  Returns Tr(rho poly(ops)) exactly (real part; imag must be 0)."""
    alg = prob["alg"]
    poly = prob["objective"] if poly is None else poly
    d = len(rho[0])
    memo = {(): V.cm_eye(d)}

    def wm(w):
        if w not in memo:
            memo[w] = V.cm_mul(wm(w[:-1]), ops[alg.names[w[-1]]])
        return memo[w]
    sr, si = F0, F0
    for w, c in poly.items():
        r, i = V.cm_trace_prod(rho, wm(w))
        sr += c * r
        si += c * i
    if si != 0:
        raise ValueError("complex expectation")
    return sr


def np_poly_matrix(prob, opsnp, poly=None):
    alg = prob["alg"]
    poly = prob["objective"] if poly is None else poly
    d = next(iter(opsnp.values())).shape[0]
    M = np.zeros((d, d), dtype=complex)
    for w, c in poly.items():
        X = np.eye(d, dtype=complex)
        for l in w:
            X = X @ opsnp[alg.names[l]]
        M += float(c) * X
    return (M + M.conj().T) / 2


# ------------------------------------------------------------------ generic tensor-product optimiser
class Scenario:
    """Bell scenario: parties = list of site letters; measurements = list of (site, letters, mode) with
    mode 'inv' (letters: one involution, signature k = #(+1)), 'proj' (one 2-outcome projector of rank k),
    or 'cg' (letters = the first d-1 rank-one projectors of a d-outcome basis measurement)."""

    def __init__(self, prob, dims, meas):
        self.prob, self.dims, self.meas = prob, dims, meas
        self.sites = list(dims.keys())

    def unitaries(self, x):
        out = []
        pos = 0
        for (site, letters, mode, k) in self.meas:
            d = self.dims[site]
            h = x[pos:pos + d * d]
            pos += d * d
            H = np.zeros((d, d), dtype=complex)
            iu = np.triu_indices(d, 1)
            nu = len(iu[0])
            H[np.diag_indices(d)] = h[:d]
            H[iu] = h[d:d + nu] + 1j * h[d + nu:d + 2 * nu]
            H = H + np.triu(H, 1).conj().T
            out.append(sla.expm(1j * H))
        return out

    def nparams(self):
        return sum(self.dims[s] ** 2 for (s, _, _, _) in self.meas)

    def local_ops(self, Us):
        ops = {}
        for (site, letters, mode, k), U in zip(self.meas, Us):
            d = self.dims[site]
            cols = [U[:, a] for a in range(d)]
            if mode == "inv":
                s = np.array([1.0] * k + [-1.0] * (d - k))
                ops[letters[0]] = (U * s) @ U.conj().T
            elif mode == "proj":
                ops[letters[0]] = U[:, :k] @ U[:, :k].conj().T
            else:
                for a, nm in enumerate(letters):
                    ops[nm] = np.outer(cols[a], cols[a].conj())
        return ops

    def globalize(self, loc):
        out = {}
        for nm, X in loc.items():
            site = nm[0]
            M = np.eye(1)
            for s in self.sites:
                M = np.kron(M, X if s == site else np.eye(self.dims[s]))
            out[nm] = M
        return out

    def value(self, x):
        ops = self.globalize(self.local_ops(self.unitaries(x)))
        M = np_poly_matrix(self.prob, ops)
        return np.linalg.eigvalsh(M)[-1]

    def optimise(self, restarts=20, seed=1, x0=None):
        rng = np.random.default_rng(seed)
        best = (-np.inf, None)
        for r in range(restarts):
            x = rng.normal(size=self.nparams()) if (x0 is None or r > 0) else x0
            res = sopt.minimize(lambda z: -self.value(z), x, method="BFGS", options={"gtol": 1e-12, "maxiter": 4000})
            if -res.fun > best[0]:
                best = (-res.fun, res.x)
        return best

    def rationalise(self, x, D=1 << 20, Dstate=None):
        Us = self.unitaries(x)
        Dstate = Dstate or D
        loc = {}
        for (site, letters, mode, k), U in zip(self.meas, Us):
            d = self.dims[site]
            # strip a global phase per column for compactness
            cols = []
            for a in range(d):
                c = U[:, a]
                j = int(np.argmax(np.abs(c)))
                c = c * np.exp(-1j * np.angle(c[j]))
                cols.append(cvec_round(c, D))
            us = gram_schmidt(cols)
            Ps = [outer_proj(u) for u in us]
            if mode == "inv":
                loc[letters[0]] = cm_lin([(1 if a < k else -1, Ps[a]) for a in range(d)], d)
            elif mode == "proj":
                loc[letters[0]] = cm_lin([(1, Ps[a]) for a in range(k)], d)
            else:
                for a, nm in enumerate(letters):
                    loc[nm] = Ps[a]
        ops = {}
        for nm, X in loc.items():
            site = nm[0]
            M = ([[F1]], [[F0]])
            for s in self.sites:
                M = cm_kron(M, X if s == site else V.cm_eye(self.dims[s]))
            ops[nm] = M
        Mnp = np_poly_matrix(self.prob, {k: cm_to_np(v) for k, v in ops.items()})
        ev, evec = np.linalg.eigh(Mnp)
        psi = evec[:, -1]
        j = int(np.argmax(np.abs(psi)))
        psi = psi * np.exp(-1j * np.angle(psi[j]))
        w = cvec_round(psi, Dstate)
        rho = rho_from_vec(w)
        return ops, rho, w


# ------------------------------------------------------------------ see-saw for 2-party 2-outcome projector problems
def _posproj(K):
    ev, U = np.linalg.eigh((K + K.conj().T) / 2)
    Uq = U[:, ev > 0]
    return Uq @ Uq.conj().T


def seesaw_projective(prob, dA, dB, restarts=200, seed=7, iters=500):
    """Alternating optimisation: each 2-outcome projector becomes the positive-eigenspace projector of its
    effective operator (ranks chosen automatically); state = top eigenvector."""
    alg = prob["alg"]
    c0, ca, cb, cab = 0.0, {}, {}, {}
    for w, c in prob["objective"].items():
        nm = [alg.names[l] for l in w]
        a = [n for n in nm if n[0] == "A"]
        b = [n for n in nm if n[0] == "B"]
        if not nm:
            c0 += float(c)
        elif a and b:
            cab[(a[0], b[0])] = float(c)
        elif a:
            ca[a[0]] = float(c)
        else:
            cb[b[0]] = float(c)
    An = [n for n in alg.names if n[0] == "A"]
    Bn = [n for n in alg.names if n[0] == "B"]
    rng = np.random.default_rng(seed)
    best = (-np.inf, None, None)
    for _ in range(restarts):
        def rnd(d):
            H = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
            return _posproj(H + H.conj().T)
        A = {n: rnd(dA) for n in An}
        B = {n: rnd(dB) for n in Bn}
        last = -9
        for _ in range(iters):
            Bop = c0 * np.eye(dA * dB)
            for n in An:
                Bop = Bop + ca.get(n, 0) * np.kron(A[n], np.eye(dB))
            for n in Bn:
                Bop = Bop + cb.get(n, 0) * np.kron(np.eye(dA), B[n])
            for (a, b), c in cab.items():
                Bop = Bop + c * np.kron(A[a], B[b])
            ev, U = np.linalg.eigh(Bop)
            val = ev[-1]
            Psi = U[:, -1].reshape(dA, dB)
            for n in An:
                M = ca.get(n, 0) * np.eye(dB) + sum(cab.get((n, b), 0) * B[b] for b in Bn)
                A[n] = _posproj(Psi @ M.T @ Psi.conj().T)
            for n in Bn:
                N = cb.get(n, 0) * np.eye(dA) + sum(cab.get((a, n), 0) * A[a] for a in An)
                B[n] = _posproj((Psi.conj().T @ N @ Psi).T)
            if abs(val - last) < 1e-15:
                break
            last = val
        if val > best[0] + 1e-12:
            best = (val, dict(A), dict(B))
    return best


def rationalise_projectors(prob, dims, local, D=1 << 22):
    """local: name -> numpy projector on its party space.  Exact rationalisation via eigenvectors +
    Gram-Schmidt; state = rounded top eigenvector of the exact operator."""
    sites = list(dims.keys())
    loc = {}
    for nm, Pm in local.items():
        d = dims[nm[0]]
        ev, U = np.linalg.eigh((Pm + Pm.conj().T) / 2)
        order = np.argsort(-ev)
        k = int(round(np.sum(ev > 0.5)))
        cols = []
        for a in order:
            c = U[:, a]
            j = int(np.argmax(np.abs(c)))
            cols.append(cvec_round(c * np.exp(-1j * np.angle(c[j])), D))
        us = gram_schmidt(cols)
        loc[nm] = cm_lin([(1, outer_proj(us[a])) for a in range(k)], d)
    ops = {}
    for nm, X in loc.items():
        M = ([[F1]], [[F0]])
        for s in sites:
            M = cm_kron(M, X if s == nm[0] else V.cm_eye(dims[s]))
        ops[nm] = M
    Mnp = np_poly_matrix(prob, {k: cm_to_np(v) for k, v in ops.items()})
    ev, evec = np.linalg.eigh(Mnp)
    psi = evec[:, -1]
    j = int(np.argmax(np.abs(psi)))
    w = cvec_round(psi * np.exp(-1j * np.angle(psi[j])), D)
    return ops, rho_from_vec(w)
