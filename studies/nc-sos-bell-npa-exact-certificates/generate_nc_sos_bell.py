#!/usr/bin/env python3
"""generate_nc_sos_bell.py -- UNTRUSTED generator of exact-rational NC-SOS certificates.

Run with:  CUDA_VISIBLE_DEVICES="" $HOME/.venvs/aletheia-gpu/bin/python3 generate_nc_sos_bell.py [ids...]

Pipelines (all outputs are re-verified exactly by verify_nc_sos_bell.py / independent_recheck.py):
  * MARGIN  (non-sharp): solve min U, then fix U = U* + delta (rational) and maximise the smallest
    eigenvalue t of Q; round Q to a dyadic/decimal grid and project EXACTLY onto the affine space of the
    identity (each ordered pair (a,b) belongs to exactly one word class, so the orthogonal projection is a
    per-class uniform correction); accept when exact Bareiss LDL^T proves Q >= 0.
  * FACIAL  (sharp, gap 0): an exact rational optimal realization gives the exact face: Q must kill
    every vector m_a psi_k.  With K a rational basis of that kernel, solve for R > 0 numerically, then
    solve the linear identity EXACTLY (free variables rounded, pivots solved by exact RREF).
"""
import json
import math
import os
import sys
import time
from fractions import Fraction

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import verify_nc_sos_bell as V  # noqa: E402
from nc_sdp_core import (basis_for, solve_sdp, Structure, round_and_certify, exact_target, to_frac)  # noqa: E402
from nc_realize import (Scenario, exact_value, cm_json, cm_kron, cm_lin, outer_proj, rho_from_vec, cvec_round,
                        cm_to_np, np_poly_matrix, cm_direct_sum, cm_scale, gram_schmidt, F0, F1)  # noqa: E402

CERT_DIR = os.path.join(HERE, "certificates")
LOG = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


# ===================================================================================== exact algebra
def rref_solve(rows, nvar, free_values):
    """rows: list of (coef dict var->Fraction, rhs Fraction).  Gaussian elimination; free variables get
    free_values[var] (Fractions); returns full solution list or raises if inconsistent."""
    M = []
    for coef, rhs in rows:
        r = [Fraction(0)] * (nvar + 1)
        for v, c in coef.items():
            r[v] += c
        r[nvar] = Fraction(rhs)
        M.append(r)
    piv_cols = []
    rowi = 0
    nrow = len(M)
    for col in range(nvar):
        # choose pivot with largest magnitude (numerical conditioning of the exact system)
        best, bi = None, None
        for i in range(rowi, nrow):
            if M[i][col] != 0 and (best is None or abs(M[i][col]) > best):
                best, bi = abs(M[i][col]), i
        if bi is None:
            continue
        M[rowi], M[bi] = M[bi], M[rowi]
        pv = M[rowi][col]
        M[rowi] = [x / pv for x in M[rowi]]
        for i in range(nrow):
            if i != rowi and M[i][col] != 0:
                f = M[i][col]
                Mi, Mr = M[i], M[rowi]
                M[i] = [a - f * b for a, b in zip(Mi, Mr)]
        piv_cols.append(col)
        rowi += 1
        if rowi == nrow:
            break
    for i in range(rowi, nrow):
        if M[i][nvar] != 0 and all(x == 0 for x in M[i][:nvar]):
            raise ValueError("inconsistent exact system")
    sol = [None] * nvar
    pivset = set(piv_cols)
    for v in range(nvar):
        if v not in pivset:
            sol[v] = Fraction(free_values[v])
    for i, col in enumerate(piv_cols):
        val = M[i][nvar]
        for v in range(nvar):
            if v not in pivset and M[i][v] != 0:
                val -= M[i][v] * sol[v]
        sol[col] = val
    return sol, piv_cols


def exact_nullspace_cols(Mrows, ncols):
    """Rational basis (list of vectors) of {x : Mrows x = 0}."""
    M = [list(r) for r in Mrows]
    piv = []
    ri = 0
    for c in range(ncols):
        p = None
        for i in range(ri, len(M)):
            if M[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        M[ri], M[p] = M[p], M[ri]
        pv = M[ri][c]
        M[ri] = [x / pv for x in M[ri]]
        for i in range(len(M)):
            if i != ri and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[ri])]
        piv.append(c)
        ri += 1
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for fcol in free:
        x = [Fraction(0)] * ncols
        x[fcol] = Fraction(1)
        for i, pc in enumerate(piv):
            x[pc] = -M[i][fcol]
        basis.append(x)
    return basis


# ===================================================================================== extras
def constraint_extras(prob, ideal_words=None):
    """Return (extras polys, mapping) where mapping lists ('mu', i) or ('ideal', i, word)."""
    alg = prob["alg"]
    extras, mapping = [], []
    for i, (_, C, c) in enumerate(prob["constraints"]):
        E = dict(C)
        V.padd(E, (), -c)
        extras.append(E)
        mapping.append(("mu", i))
        if ideal_words is not None and c == 0:
            for u in ideal_words:
                f = {u: Fraction(1)}
                fd = {alg.adjoint(u): Fraction(1)}
                P = V.pmul(alg, f, C)
                for w, v in V.pmul(alg, C, fd).items():
                    V.padd(P, w, v)
                if P:
                    extras.append(P)
                    mapping.append(("ideal", i, u))
    return extras, mapping


def unpack_extras(prob, mapping, z):
    mus = [Fraction(0)] * len(prob["constraints"])
    ideals = [dict() for _ in prob["constraints"]]
    for (mp, zj) in zip(mapping, z):
        if mp[0] == "mu":
            mus[mp[1]] = zj
        else:
            V.padd(ideals[mp[1]], mp[2], zj)
    return mus, ideals


def filter_representable(prob, basis, extras, mapping):
    st = Structure(prob["alg"], basis)
    ke, km = [], []
    for E, mp in zip(extras, mapping):
        if all(w in st.rep_of for w in E):
            ke.append(E)
            km.append(mp)
    return ke, km


# ===================================================================================== MARGIN pipeline
def rat_ceil(x, den):
    return Fraction(math.ceil(x * den), den)


def margin_certificate(prob, basis, ideal_words=None, deltas=None, z_den=10 ** 6, U_den=10 ** 14):
    extras, mapping = constraint_extras(prob, ideal_words)
    extras, mapping = filter_representable(prob, basis, extras, mapping)
    r0 = solve_sdp(prob, basis, extras=extras)
    U0 = r0["U"]
    log("   min-U solve:", r0["status"], "U0=%.13f" % U0, "nextras", len(extras))
    deltas = deltas or [1e-12, 2e-12, 5e-12, 1e-11, 2e-11, 5e-11, 1e-10, 2e-10, 5e-10, 1e-9, 3e-9, 1e-8, 3e-8,
                        1e-7, 3e-7, 1e-6, 1e-5]
    z_r = [Fraction(int(round(v * z_den)), z_den) for v in r0["z"]] if len(extras) else []
    for d in deltas:
        U = rat_ceil(U0 + d, U_den)
        zf = [float(v) for v in z_r]
        rr = solve_sdp(prob, basis, extras=extras, U_fixed=float(U), maximize_margin=True,
                       z_fixed=zf if len(extras) else None)
        if rr["R"] is None or rr["t"] is None:
            continue
        t = rr["t"]
        if t <= 0:
            continue
        den = 10 ** max(8, int(math.ceil(-math.log10(t))) + 4)
        ok, rank, msg, Q = round_and_certify(prob, basis, rr["Q"], U, extras, z_r, den)
        log("   delta=%.0e t=%.2e den=1e%d %s %s" % (d, t, int(round(math.log10(den))), ok, msg))
        if ok:
            mus, ideals = unpack_extras(prob, mapping, z_r)
            return dict(U=U, mus=mus, ideals=ideals, Q=Q, rank=rank, U0=U0)
    raise RuntimeError("margin pipeline failed")


# ===================================================================================== FACIAL pipeline
def moment_kernel(prob, basis, components):
    """components: list of (ops dict name->exact matrix, psi exact Q(i) vector).  Returns rational basis K
    (list of m-vectors) of {x real : sum_a x_a m_a psi_k = 0 for all k}."""
    alg = prob["alg"]
    rows = []
    for ops, psi in components:
        d = len(psi)
        vecs = []
        for w in basis:
            v = list(psi)
            for l in reversed(w):
                X = ops[alg.names[l]]
                nv = []
                for i in range(d):
                    re_, im_ = F0, F0
                    for j in range(d):
                        a, b = X[0][i][j], X[1][i][j]
                        if a or b:
                            c, e = v[j]
                            re_ += a * c - b * e
                            im_ += a * e + b * c
                    nv.append((re_, im_))
                v = nv
            vecs.append(v)
        for i in range(d):
            rows.append([vecs[a][i][0] for a in range(len(basis))])
            rows.append([vecs[a][i][1] for a in range(len(basis))])
    rows = [r for r in rows if any(x != 0 for x in r)]
    return exact_nullspace_cols(rows, len(basis))


def facial_certificate(prob, basis, U, components, ideal_words=None, z_den=10 ** 6, r_den=10 ** 9):
    alg = prob["alg"]
    extras, mapping = constraint_extras(prob, ideal_words)
    extras, mapping = filter_representable(prob, basis, extras, mapping)
    Kq = moment_kernel(prob, basis, components)
    m, k = len(basis), len(Kq)
    log("   facial: basis %d, kernel dim %d, extras %d" % (m, k, len(extras)))
    Knp = np.array([[float(Kq[j][a]) for j in range(k)] for a in range(m)])
    # orthonormalise numerically for the SDP, keep an exact transform: Knp = Qo Rt  ->  use Qo for solving
    Qo, Rt = np.linalg.qr(Knp)
    rr = solve_sdp(prob, basis, extras=extras, U_fixed=float(U), maximize_margin=True, K=Qo)
    log("   facial SDP:", rr["status"], "t=%.3e" % (rr["t"] or float("nan")))
    if rr["R"] is None or rr["t"] is None or rr["t"] <= 1e-9:
        raise RuntimeError("facial SDP failed (face too small?)")
    # R in exact K coordinates: Q = Qo R Qo^T = K (Rt^{-1} R Rt^{-T}) K^T
    Rinv = np.linalg.inv(Rt)
    Rk = Rinv @ rr["R"] @ Rinv.T
    st = Structure(alg, basis)
    T = exact_target(prob, st, U, [], [])  # constant & objective part only
    # unknown layout: R_pq (p<=q) then z_j
    pairs = [(p, q) for p in range(k) for q in range(p, k)]
    pidx = {pq: i for i, pq in enumerate(pairs)}
    nR = len(pairs)
    nv = nR + len(extras)
    rows = []
    for r, grp in st.groups.items():
        coef = {}
        for (a, b) in grp:
            for p in range(k):
                kap = Kq[p][a]
                if kap == 0:
                    continue
                for q in range(k):
                    kbq = Kq[q][b]
                    if kbq == 0:
                        continue
                    v = pidx[(p, q) if p <= q else (q, p)]
                    coef[v] = coef.get(v, 0) + kap * kbq
        for j, E in enumerate(extras):
            c = E.get(r, 0)
            if c:
                coef[nR + j] = coef.get(nR + j, 0) - c
        rows.append((coef, T.get(r, Fraction(0))))
    free = {}
    for i, (p, q) in enumerate(pairs):
        free[i] = to_frac(Rk[p, q], r_den)
    for j in range(len(extras)):
        free[nR + j] = to_frac(rr["z"][j], z_den)
    sol, piv = rref_solve(rows, nv, free)
    Rex = [[Fraction(0)] * k for _ in range(k)]
    for i, (p, q) in enumerate(pairs):
        Rex[p][q] = Rex[q][p] = sol[i]
    okR, rankR, msgR = V.rational_psd(Rex)
    log("   exact R PSD:", okR, rankR, msgR)
    if not okR:
        raise RuntimeError("exact facial R not PSD")
    Q = [[Fraction(0)] * m for _ in range(m)]
    for a in range(m):
        for b in range(a, m):
            s = Fraction(0)
            for p in range(k):
                if Kq[p][a] == 0:
                    continue
                for q in range(k):
                    if Kq[q][b] != 0 and Rex[p][q] != 0:
                        s += Kq[p][a] * Rex[p][q] * Kq[q][b]
            Q[a][b] = Q[b][a] = s
    ok, rank, msg = V.rational_psd(Q)
    z = sol[nR:]
    mus, ideals = unpack_extras(prob, mapping, z)
    return dict(U=Fraction(U), mus=mus, ideals=ideals, Q=Q, rank=rank, U0=float(U))


# ===================================================================================== realizations
def pauli():
    Z = ([[F1, F0], [F0, -F1]], [[F0, F0], [F0, F0]])
    X = ([[F0, F1], [F1, F0]], [[F0, F0], [F0, F0]])
    Y = ([[F0, F0], [F0, F0]], [[F0, -F1], [F1, F0]])
    I = V.cm_eye(2)
    return I, X, Y, Z


def kron_all(mats):
    M = ([[F1]], [[F0]])
    for X in mats:
        M = cm_kron(M, X)
    return M


def generic_realization(prob, dims, meas, restarts=12, seed=1, D=1 << 20):
    sc = Scenario(prob, dims, meas)
    val, x = sc.optimise(restarts=restarts, seed=seed)
    ops, rho, w = sc.rationalise(x, D=D)
    L = exact_value(prob, ops, rho)
    log("   realization: numeric %.13f exact %.13f (dims %s)" % (val, float(L), dims))
    return ops, rho, len(rho[0])


def inv_meas(prob):
    return [(n[0], [n], "inv", 1) for n in prob["alg"].names]


def proj_meas(prob, ranks=None):
    names = prob["alg"].names
    ranks = ranks or [1] * len(names)
    return [(n[0], [n], "proj", k) for n, k in zip(names, ranks)]


def cg_meas(prob, d):
    out = []
    for g in prob["groups"]:
        out.append((g[0][0], g, "cg", None))
    return out


def four_squares(N):
    for a in range(math.isqrt(N), -1, -1):
        for b in range(a, -1, -1):
            r = N - a * a - b * b
            if r < 0:
                continue
            for c in range(min(b, math.isqrt(r)), -1, -1):
                d2 = r - c * c
                d = math.isqrt(d2)
                if d * d == d2 and d <= c:
                    return a, b, c, d
    raise ValueError


def tilted_ops(alpha):
    """Exact Gaussian-rational tilted-CHSH optimum: Alice qubit (Z, X), Bob C^4 with B0 = Z(x)I,
    B1 = c Z(x)I + [[0,P],[P^+,0]], PP^+ = (1-c^2) I via a four-square decomposition."""
    alpha = Fraction(alpha)
    c2mu_sq = None
    # AMP: alpha = 2/sqrt(1+2 tan^2 2theta), tan mu = sin 2theta  ->  cos 2mu = (1 - s^2)/(1 + s^2), s = sin2theta
    tan2 = (Fraction(4) / (alpha * alpha) - 1) / 2          # tan^2 2theta
    sin2 = tan2 / (1 + tan2)                                 # sin^2 2theta
    c = (1 - sin2) / (1 + sin2)                              # cos 2mu = (1 - tan^2 mu)/(1 + tan^2 mu)
    s2 = 1 - c * c
    D = math.isqrt(s2.denominator)
    if D * D != s2.denominator:
        raise ValueError("denominator not square")
    a1, a2, b1, b2 = four_squares(s2.numerator)
    I, X, Y, Z = pauli()
    Fd = Fraction(1, D)
    P = ([[a1 * Fd, b1 * Fd], [-b1 * Fd, a1 * Fd]], [[a2 * Fd, b2 * Fd], [b2 * Fd, -a2 * Fd]])
    # K = [[0, P], [P^+, 0]]
    Kr = [[F0] * 4 for _ in range(4)]
    Ki = [[F0] * 4 for _ in range(4)]
    for i in range(2):
        for j in range(2):
            Kr[i][2 + j] = P[0][i][j]
            Ki[i][2 + j] = P[1][i][j]
            Kr[2 + j][i] = P[0][i][j]
            Ki[2 + j][i] = -P[1][i][j]
    B0loc = cm_kron(Z, I)
    B1loc = cm_lin([(c, B0loc), (1, (Kr, Ki))], 4)
    I4 = V.cm_eye(4)
    ops = {"A0": cm_kron(Z, I4), "A1": cm_kron(X, I4), "B0": cm_kron(I, B0loc), "B1": cm_kron(I, B1loc)}
    return ops, c


def top_eigvecs_exact(prob, ops, lam, poly=None):
    """Rational basis of ker(B - lam I) for the exact operator B (Gaussian rationals) -> list of Q(i) vectors."""
    alg = prob["alg"]
    poly = prob["objective"] if poly is None else poly
    d = len(next(iter(ops.values()))[0])
    Bm = cm_lin([], d)
    memo = {(): V.cm_eye(d)}

    def wm(w):
        if w not in memo:
            memo[w] = V.cm_mul(wm(w[:-1]), ops[alg.names[w[-1]]])
        return memo[w]
    for w, c in poly.items():
        Bm = cm_lin([(1, Bm), (c, wm(w))], d)
    Bm = cm_lin([(1, Bm), (-lam, V.cm_eye(d))], d)
    # real 2d x 2d system [[R,-I],[I,R]] (x_r; x_i) = 0
    R, Im = Bm
    rows = []
    for i in range(d):
        rows.append([R[i][j] for j in range(d)] + [-Im[i][j] for j in range(d)])
        rows.append([Im[i][j] for j in range(d)] + [R[i][j] for j in range(d)])
    ns = exact_nullspace_cols(rows, 2 * d)
    vecs = [[(x[j], x[d + j]) for j in range(d)] for x in ns]
    return vecs


# ===================================================================================== JSON assembly
def gram_json(Q):
    m = len(Q)
    ent = []
    for i in range(m):
        for j in range(i, m):
            if Q[i][j] != 0:
                ent.append([i, j, V.rstr(Q[i][j])])
    return {"size": m, "entries": ent}


def build_cert(cid, prob, basis, cert, ops, rho, reference, novelty, notes):
    pname, params, family, level = V.REGISTRY[cid]
    alg = prob["alg"]
    obj = {
        "schema": V.SCHEMA, "id": cid, "problem": {"name": pname, "params": params}, "family": family,
        "npa_level": level, "objective": V.poly_to_json(alg, prob["objective"]),
        "constraints": [{"name": n, "poly": V.poly_to_json(alg, p), "value": V.rstr(c)}
                        for (n, p, c) in prob["constraints"]],
        "upper_bound": V.rstr(cert["U"]), "multipliers": [V.rstr(x) for x in cert["mus"]],
        "ideal_multipliers": [V.poly_to_json(alg, f) for f in cert["ideals"]],
        "basis": [alg.word_names(w) for w in basis], "gram": gram_json(cert["Q"]),
        "realization": {"dim": len(rho[0]), "rho": cm_json(rho),
                        "operators": {n: cm_json(ops[n]) for n in alg.names}},
        "reference": reference, "novelty": novelty, "notes": notes,
    }
    # fill claims by running the trusted verifier with placeholder claims, then copying its recomputation
    obj["claims"] = {k: None for k in V.CLAIM_KEYS}
    claims = compute_claims(obj)
    obj["claims"] = claims
    raw = V.canonical_dumps(obj).encode("ascii")
    res = V.verify_certificate(raw, expected_id=cid)
    return raw, res


def compute_claims(obj):
    """Recompute claims with the trusted verifier's own functions (claims are re-checked on load)."""
    cid = obj["id"]
    pname, params, _, _ = V.REGISTRY[cid]
    prob = V.build_problem(pname, params)
    alg = prob["alg"]
    U = V.rat(obj["upper_bound"])
    mults = [V.rat(x) for x in obj["multipliers"]]
    ideals = [V.poly_from_json(alg, f) for f in obj["ideal_multipliers"]]
    basis_nf = [alg.parse_word(b) for b in obj["basis"]]
    m = len(basis_nf)
    Q = [[Fraction(0)] * m for _ in range(m)]
    entries = []
    for i, j, v in obj["gram"]["entries"]:
        Q[i][j] = Q[j][i] = V.rat(v)
        entries.append((i, j, V.rat(v)))
    ok, rank, msg = V.rational_psd(Q)
    if not ok:
        raise RuntimeError("Gram not PSD at assembly: " + msg)
    rz = obj["realization"]
    d = rz["dim"]
    rho = V.parse_cmatrix(rz["rho"], d)
    ops = {n: V.parse_cmatrix(rz["operators"][n], d) for n in alg.names}
    L = exact_value(prob, ops, rho)
    cvals = [exact_value(prob, ops, rho, poly=cp_) for (_, cp_, _) in prob["constraints"]]
    cb, _ = V.eval_classical(prob)
    refres = V.check_reference(obj["reference"], U, L)
    return {
        "upper_bound": V.rstr(U), "upper_bound_decimal": V.decimal_str(U),
        "lower_bound": V.rstr(L), "lower_bound_decimal": V.decimal_str(L),
        "gap": V.rstr(U - L), "gap_decimal": V.decimal_str(U - L), "sharp": (U == L),
        "classical_bound": V.rstr(cb), "constraint_values": [V.rstr(v) for v in cvals],
        "basis_size": m, "gram_rank": rank, "gram_nonzeros": len(entries), "reference_check": refres,
        "reduced_digest": V.reduced_digest(cid, U, mults, ideals, basis_nf, entries, alg),
    }


def sqrt_ref(label, a, c, r, tol):
    return {"kind": "sqrt", "label": label, "a": V.rstr(a), "c": V.rstr(c), "r": V.rstr(r), "tolerance": V.rstr(tol)}


def rat_ref(label, v):
    return {"kind": "rational", "label": label, "value": V.rstr(v), "tolerance": "0"}


def write_cert(cid, raw, res, t0):
    os.makedirs(CERT_DIR, exist_ok=True)
    with open(os.path.join(CERT_DIR, cid + ".json"), "wb") as fh:
        fh.write(raw)
    log("  WROTE %s: U=%s (%s) L=%s gap=%s sharp=%s basis=%d rank=%d size=%.1fKB [%.1fs]" % (
        cid, res["upper_bound_decimal"], res["upper_bound"][:40], res["lower_bound_decimal"], res["gap_decimal"],
        res["sharp"], res["basis_size"], res["gram_rank"], len(raw) / 1024.0, time.time() - t0))


# ===================================================================================== per-certificate recipes
def explicit_basis(prob, words):
    alg = prob["alg"]
    return [alg.reduce(alg.parse_word(w)) for w in words]


TOL10 = Fraction(1, 10 ** 10)


def gen_A01():
    prob = V.build_problem("CHSH", {})
    B = basis_for(prob["alg"], "1")
    cert = margin_certificate(prob, B)
    ops, rho, d = generic_realization(prob, {"A": 2, "B": 2}, inv_meas(prob))
    return prob, B, cert, ops, rho, sqrt_ref("2*sqrt(2)", 0, 2, 2, TOL10), "N0", \
        "Tsirelson bound; analytic SOS known (Tsirelson 1980, NPA 2008); here a rational level-1 Gram certificate."


def gen_tilted(cid, alpha):
    prob = V.build_problem("tilted_CHSH", {"alpha": V.rstr(alpha)})
    B = basis_for(prob["alg"], "1+AB")
    ops, c = tilted_ops(alpha)
    lam = Fraction(0)
    # exact max = sqrt(8 + 2 alpha^2), rational for this alpha
    val2 = 8 + 2 * alpha * alpha
    num, den = math.isqrt(val2.numerator), math.isqrt(val2.denominator)
    lam = Fraction(num, den)
    if lam * lam != val2:
        raise ValueError("not a rational Tsirelson bound")
    vecs = top_eigvecs_exact(prob, ops, lam)
    log("   tilted: cos2mu=%s, eigenspace dim %d" % (c, len(vecs)))
    comps = [(ops, v) for v in vecs]
    cert = facial_certificate(prob, B, lam, comps)
    rho = rho_from_vec(vecs[0])
    return prob, B, cert, ops, rho, rat_ref("sqrt(8+2*alpha^2)", lam), "N0", (
        "Sharp tilted-CHSH Tsirelson bound sqrt(8+2a^2) = %s (Acin-Massar-Pironio 2012; analytic SOS in S_{1+AB}: "
        "Bamps-Pironio 2015, rational at this alpha).  Exact realization: Alice qubit (Z,X); Bob's two qubit "
        "observables need cos(2mu) = %s, impossible with rational Bloch vectors (Witt cancellation), so Bob "
        "uses the 4-dim Gaussian-rational representation B0 = Z(x)I, B1 = c Z(x)I + [[0,P],[P^+,0]] with "
        "PP^+ = (1-c^2)I from a four-square decomposition; rho = top eigenvector (exact)." % (V.rstr(lam), V.rstr(c)))


def gen_A04():
    prob = V.build_problem("Mermin3", {})
    B = explicit_basis(prob, [[], ["A0", "B0", "C0"], ["A0", "B1", "C1"], ["A1", "B0", "C1"], ["A1", "B1", "C0"]])
    I, X, Y, Z = pauli()
    ops = {"A0": kron_all([X, I, I]), "A1": kron_all([Y, I, I]), "B0": kron_all([I, X, I]),
           "B1": kron_all([I, Y, I]), "C0": kron_all([I, I, X]), "C1": kron_all([I, I, Y])}
    psi = [(F1, F0)] + [(F0, F0)] * 6 + [(F1, F0)]
    cert = facial_certificate(prob, B, Fraction(4), [(ops, psi)])
    rho = rho_from_vec(psi)
    return prob, B, cert, ops, rho, rat_ref("4", Fraction(4)), "N0", \
        "Mermin-3 algebraic maximum 4 (each term a commuting product of involutions); GHZ with X,Y attains it."


def gen_A05():
    prob = V.build_problem("Svetlichny3", {})
    B = basis_for(prob["alg"], "1+AB+AC+BC")
    cert = margin_certificate(prob, B)
    ops, rho, d = generic_realization(prob, {"A": 2, "B": 2, "C": 2}, inv_meas(prob))
    return prob, B, cert, ops, rho, sqrt_ref("4*sqrt(2)", 0, 4, 2, TOL10), "N0", \
        "Svetlichny quantum maximum 4*sqrt(2) (analytic: Mitchell-Popescu-Roberts 2004)."


def gen_A06():
    prob = V.build_problem("GYNI3", {})
    alg = prob["alg"]
    B = basis_for(alg, "1+AB+ABC")
    comps = []
    best = None
    from itertools import product as iprod
    for vals in iprod((0, 1), repeat=6):
        ops = {n: ([[Fraction(v)]], [[F0]]) for n, v in zip(alg.names, vals)}
        rho = V.cm_eye(1)
        L = exact_value(prob, ops, rho)
        if L == Fraction(1, 4):
            comps.append((ops, [(F1, F0)]))
            if best is None:
                best = (ops, rho)
    log("   GYNI optimal deterministic strategies:", len(comps))
    cert = facial_certificate(prob, B, Fraction(1, 4), comps)
    return prob, B, cert, best[0], best[1], rat_ref("1/4", Fraction(1, 4)), "N0", (
        "GYNI (Almeida et al. 2010): quantum = classical = 1/4, analytic rational SOS in that paper.  NOTE: "
        "the NPA level 1+AB+AC+BC gives 0.29128... > 1/4 (numerically), the bound needs the ABC words; "
        "realization: 1-dimensional deterministic classical strategy.")


def gen_A07():
    prob = V.build_problem("PeresMermin", {})
    rows = [["M%d%d" % (i, j) for j in (1, 2, 3)] for i in (1, 2, 3)]
    cols = [["M%d%d" % (i, j) for i in (1, 2, 3)] for j in (1, 2, 3)]
    B = explicit_basis(prob, [[]] + rows + cols)
    I, X, Y, Z = pauli()
    sq = {"M11": kron_all([Z, I]), "M12": kron_all([I, Z]), "M13": kron_all([Z, Z]),
          "M21": kron_all([I, X]), "M22": kron_all([X, I]), "M23": kron_all([X, X]),
          "M31": kron_all([Z, X]), "M32": kron_all([X, Z]), "M33": kron_all([Y, Y])}
    comps = []
    for k in range(4):
        psi = [(F1 if i == k else F0, F0) for i in range(4)]
        comps.append((sq, psi))
    cert = facial_certificate(prob, B, Fraction(6), comps)
    rho = cm_scale(V.cm_eye(4), Fraction(1, 4))
    return prob, B, cert, sq, rho, rat_ref("6", Fraction(6)), "N0", \
        "Peres-Mermin square: state-independent value 6 (Cabello 2008); maximally mixed 2-qubit state."


def kcbs_realization(prob, D=1 << 22):
    # pentagram: v_i = (sin t cos(4 pi i/5), sin t sin(4 pi i/5), cos t), cos^2 t = 1/sqrt 5
    ct = 5 ** -0.25
    st_ = math.sqrt(1 - ct * ct)
    vs = []
    for i in range(4):
        ang = 4 * math.pi * i / 5
        vs.append([Fraction(int(round(x * D)), D) for x in (st_ * math.cos(ang), st_ * math.sin(ang), ct)])
    def dot(a, b):
        return sum((x * y for x, y in zip(a, b)), Fraction(0))
    for i in range(1, 4):
        p = vs[i - 1]
        f = dot(vs[i], p) / dot(p, p)
        vs[i] = [x - f * y for x, y in zip(vs[i], p)]
    v0, v3 = vs[0], vs[3]
    v4 = [v3[1] * v0[2] - v3[2] * v0[1], v3[2] * v0[0] - v3[0] * v0[2], v3[0] * v0[1] - v3[1] * v0[0]]
    vs.append(v4)
    ops = {}
    for i, v in enumerate(vs):
        ops["P%d" % i] = outer_proj([(x, F0) for x in v])
    Mnp = np_poly_matrix(prob, {k: cm_to_np(v) for k, v in ops.items()})
    ev, evec = np.linalg.eigh(Mnp)
    psi = evec[:, -1].real
    w = [(Fraction(int(round(x * D)), D), F0) for x in psi]
    return ops, rho_from_vec(w)


def gen_A08():
    prob = V.build_problem("KCBS", {})
    B = basis_for(prob["alg"], "1")
    cert = margin_certificate(prob, B)
    ops, rho = kcbs_realization(prob)
    log("   KCBS realization %.13f" % float(exact_value(prob, ops, rho)))
    return prob, B, cert, ops, rho, sqrt_ref("sqrt(5)", 0, 1, 5, TOL10), "N0", \
        "KCBS: Lovasz theta(C5) = sqrt(5) (Klyachko et al. 2008; Cabello-Severini-Winter); rational pentagram in R^3."


def gen_A09():
    prob = V.build_problem("Elegant", {})
    B = basis_for(prob["alg"], "1")
    cert = margin_certificate(prob, B)
    ops, rho, d = generic_realization(prob, {"A": 2, "B": 2}, inv_meas(prob))
    return prob, B, cert, ops, rho, sqrt_ref("4*sqrt(3)", 0, 4, 3, TOL10), "N0", \
        "Gisin's elegant Bell inequality, quantum maximum 4*sqrt(3) (Gisin 2007)."


def hardy_realization(prob, D=1 << 22):
    import scipy.optimize as so

    def build(th, exact=False):
        def vec(t):
            if exact:
                return [Fraction(int(round(math.cos(t) * D)), D), Fraction(int(round(math.sin(t) * D)), D)]
            return np.array([math.cos(t), math.sin(t)])
        return [vec(t) for t in th]

    def perp(v):
        return [-v[1], v[0]] if isinstance(v, list) else np.array([-v[1], v[0]])

    def val(th):
        a0, a1, b0, b1 = build(th)
        cons = np.array([np.kron(a0, perp(b1)), np.kron(perp(a1), b0), np.kron(a1, b1)])
        _, _, vt = np.linalg.svd(cons)
        psi = vt[-1]
        return (np.kron(a0, b0) @ psi) ** 2
    best = None
    rng = np.random.default_rng(3)
    for _ in range(40):
        r = so.minimize(lambda t: -val(t), rng.uniform(0, math.pi, 4), method="Nelder-Mead",
                        options={"xatol": 1e-13, "fatol": 1e-16, "maxiter": 20000})
        if best is None or r.fun < best.fun:
            best = r
    a0, a1, b0, b1 = build(best.x, exact=True)

    def kr(u, v):
        return [x * y for x in u for y in v]
    rows = [kr(a0, perp(b1)), kr(perp(a1), b0), kr(a1, b1)]
    ns = exact_nullspace_cols(rows, 4)
    psi = [(x, F0) for x in ns[0]]
    I2 = V.cm_eye(2)
    P = lambda v: outer_proj([(x, F0) for x in v])
    ops = {"A0": cm_kron(P(a0), I2), "A1": cm_kron(P(a1), I2), "B0": cm_kron(I2, P(b0)), "B1": cm_kron(I2, P(b1))}
    return ops, rho_from_vec(psi)


def gen_A10():
    prob = V.build_problem("Hardy", {})
    alg = prob["alg"]
    B = basis_for(alg, "1+AB")
    ideal_words = basis_for(alg, "1+AB")
    cert = margin_certificate(prob, B, ideal_words=ideal_words)
    ops, rho = hardy_realization(prob)
    a, c, r = Fraction(-11, 2), Fraction(5, 2), Fraction(5)
    return prob, B, cert, ops, rho, sqrt_ref("(5*sqrt(5)-11)/2", a, c, r, TOL10), "N0", (
        "Hardy paradox: max P(A0=0,B0=0) under the three Hardy zero constraints.  Each constraint operator is "
        "a projector, so <C_i> = 0 forces C_i rho = 0 and ideal terms f_i C_i + C_i f_i^+ are admissible "
        "(exact Positivstellensatz with left-ideal); the plain Lagrangian needs multipliers -> infinity.  "
        "Analytic maximum (5 sqrt5 - 11)/2 for all dimensions: Rabelo-Zhi-Scarani 2012.  The rational "
        "2-qubit realization satisfies the three zero constraints EXACTLY.")


def gen_chained(N, ref):
    prob = V.build_problem("Chained", {"N": N})
    B = basis_for(prob["alg"], "1")
    cert = margin_certificate(prob, B)
    ops, rho, d = generic_realization(prob, {"A": 2, "B": 2}, inv_meas(prob))
    return prob, B, cert, ops, rho, ref, "N0", \
        "Braunstein-Caves chained N=%d: 2N cos(pi/2N) (Wehner 2006 analytic SDP proof)." % N


def clifford4():
    """Four pairwise anticommuting Hermitian involutions on C^4 with Gaussian-integer entries."""
    I, X, Y, Z = pauli()
    return [cm_kron(X, I), cm_kron(Y, I), cm_kron(Z, X), cm_kron(Z, Y)]


def i3322_exact(prob):
    """Qubit optimum 1/4 uses three coplanar Bloch vectors at mutual 60/120 degrees, impossible with
    rational vectors in Q^3; in Q^4 take a1 = (1,1,1,1)/2, a2 = (-1,1,1,1)/2, a3 = a2 - a1 = (-1,0,0,0)
    (Gram [[1,1/2,-1/2],[1/2,1,1/2],[-1/2,1/2,1]]) and A_i = sum_k a_ik Gamma_k, P_i = (1 + A_i)/2
    on C^4 (two copies of the qubit configuration).  Same configuration for Bob; rho = exact eigenvector
    of the Bell operator for the rational eigenvalue 1/4."""
    G = clifford4()
    h = Fraction(1, 2)
    vecs = [(h, h, h, h), (-h, h, h, h), (-1, 0, 0, 0)]
    I4 = V.cm_eye(4)
    loc = []
    for v in vecs:
        A = cm_lin([(c, g) for c, g in zip(v, G)], 4)
        loc.append(cm_lin([(h, I4), (h, A)], 4))
    ops = {}
    for i in range(3):
        ops["A%d" % (i + 1)] = cm_kron(loc[i], I4)
        ops["B%d" % (i + 1)] = cm_kron(I4, loc[i])
    Mnp = np_poly_matrix(prob, {k: cm_to_np(v) for k, v in ops.items()})
    top = np.linalg.eigvalsh(Mnp)[-1]
    log("   I3322 Clifford realization: numeric top eigenvalue %.15f" % top)
    vecs_ex = top_eigvecs_exact(prob, ops, Fraction(1, 4))
    if not vecs_ex:
        raise RuntimeError("1/4 not an eigenvalue")
    rho = rho_from_vec(vecs_ex[0])
    return ops, rho


def gen_i3322(level):
    prob = V.build_problem("I3322", {})
    B = basis_for(prob["alg"], level)
    cert = margin_certificate(prob, B)
    ops, rho = i3322_exact(prob)
    log("   exact L =", exact_value(prob, ops, rho))
    return prob, B, cert, ops, rho, None, "N0", (
        "I3322 (Collins-Gisin 2004 table).  Literature NPA values (Tavakoli et al. RMP 2024 Table II): "
        "1+AB 0.25147090, L2 0.25093972, L3 0.25087556, L4 0.25087538; exact/rational I3322 certificates "
        "already exist (Naceur-Wang-Magron-Acin arXiv:2512.17713; Mghirbi 2026 word length 4, 0.2508753855). "
        "Realization: exact value 1/4 = qubit optimum, realised on C^4 (x) C^4 with Clifford generators because the "
        "60-degree qubit configuration has no rational Bloch vectors in Q^3 (numerical searches in d = 3, 4 "
        "found no value above 1/4).")


def gen_cglmp(d, level, ref):
    prob = V.build_problem("CGLMP", {"d": d})
    B = basis_for(prob["alg"], level)
    cert = margin_certificate(prob, B)
    ops, rho, dd = generic_realization(prob, {"A": d, "B": d}, cg_meas(prob, d), restarts=8)
    return prob, B, cert, ops, rho, ref, "N1_provisional", (
        "CGLMP I_%d with orthogonal projector algebra (Collins-Gisin elimination of the last outcome).  "
        "Published NPA values (NPA 2008 Table 1) are floating point; no exact rational CGLMP certificate "
        "found in the literature check (absence not proven).  Exact rational d=%d realization." % (d, d))


def gen_i4422(level):
    prob = V.build_problem("I4422", {})
    B = basis_for(prob["alg"], level)
    cert = margin_certificate(prob, B)
    # see-saw over projective qutrit strategies (ranks chosen automatically) reaches Pal-Vertesi's 0.2878683
    from nc_realize import seesaw_projective, rationalise_projectors
    val, Aq, Bq = seesaw_projective(prob, 3, 3, restarts=120, seed=7)
    loc = dict(Aq)
    loc.update(Bq)
    ops, rho = rationalise_projectors(prob, {"A": 3, "B": 3}, loc)
    log("   I4422 see-saw %.13f -> exact %.13f" % (val, float(exact_value(prob, ops, rho))))
    return prob, B, cert, ops, rho, None, "N0", (
        "I4422 = Collins-Gisin 2004 eq. (38) = Brunner-Gisin I^1_4422 = Pal-Vertesi A7 (quantum 0.2878683 in "
        "real qutrits, NPA level 2+aa'b).  Rational certified bounds for A7 already appear in "
        "Naceur-Wang-Magron-Acin arXiv:2512.17713 (values in figures).  Exact rational qutrit realization.")


def gen_di(cid, s):
    s = Fraction(s)
    prob = V.build_problem("DI_guess_CHSH", {"s": V.rstr(s)})
    alg = prob["alg"]
    B = basis_for(alg, "1+AB+E")
    # P_guess = 1/2 + m/2 with m = sqrt(2 - s^2/4); tilted alpha = 2m / sqrt(2 - m^2) = 4m/s
    m2 = 2 - s * s / 4
    m = Fraction(math.isqrt(m2.numerator), math.isqrt(m2.denominator))
    if m * m != m2:
        raise ValueError("non-rational m")
    pg = Fraction(1, 2) + m / 2
    alpha = 4 * m / s
    tprob = V.build_problem("tilted_CHSH", {"alpha": V.rstr(alpha)})
    tops, c = tilted_ops(alpha)
    lam = 2 * (2 - m * m) ** 0  # placeholder
    val2 = 8 + 2 * alpha * alpha
    lam = Fraction(math.isqrt(val2.numerator), math.isqrt(val2.denominator))
    vecs = top_eigvecs_exact(tprob, tops, lam)
    psi0 = vecs[0]
    d0 = len(psi0)
    rho0 = rho_from_vec(psi0)
    # branch 1: (A0, A1, B0, B1) -> (-A0, A1, -B1, -B0) preserves CHSH and flips <A0>
    neg = lambda X: cm_scale(X, -1)
    br1 = {"A0": neg(tops["A0"]), "A1": tops["A1"], "B0": neg(tops["B1"]), "B1": neg(tops["B0"])}
    # in branch 0 the tilted optimum has <A0> = +m > 0, so Eve guesses +1 there (E = 1 on branch 0)
    ops = {}
    for n in ("A0", "A1", "B0", "B1"):
        ops[n] = cm_direct_sum(tops[n], br1[n])
    Z0 = cm_scale(V.cm_eye(d0), 0)
    ops["E"] = cm_direct_sum(V.cm_eye(d0), Z0)
    rho = cm_direct_sum(cm_scale(rho0, Fraction(1, 2)), cm_scale(rho0, Fraction(1, 2)))
    zero = [(F0, F0)] * d0
    comps = [(ops, list(psi0) + zero), (ops, zero + list(psi0))]
    cert = facial_certificate(prob, B, pg, comps)
    return prob, B, cert, ops, rho, rat_ref("1/2+sqrt(2-s^2/4)/2", pg), "N0", (
        "Device-independent guessing probability of A0 given CHSH = %s: P_guess = 1/2 + sqrt(2 - s^2/4)/2 = %s "
        "exactly (Pironio et al. 2010 analytic local bound; Masanes-Pironio-Acin 2011 analytic tangent SOS).  "
        "Eve is a commuting projector E; the multiplier certifies the tangent line, so for ANY state with "
        "<CHSH> = s the guessing probability is <= %s, i.e. H_min(A0|E) >= -log2(%s).  Realization: Eve's two "
        "branches are the tilted-CHSH (alpha = %s) optimum and its relabelled copy (direct sum, d = %d)." % (
            V.rstr(s), V.rstr(pg), V.rstr(pg), V.rstr(pg), V.rstr(alpha), 2 * d0))


RECIPES = {
    "A01_CHSH": gen_A01,
    "A02_tilted_CHSH_alpha_2_7": lambda: gen_tilted("A02", Fraction(2, 7)),
    "A03_tilted_CHSH_alpha_14_17": lambda: gen_tilted("A03", Fraction(14, 17)),
    "A04_Mermin3": gen_A04,
    "A05_Svetlichny3": gen_A05,
    "A06_GYNI_3party": gen_A06,
    "A07_Peres_Mermin": gen_A07,
    "A08_KCBS_pentagon": gen_A08,
    "A09_Elegance_Gisin": gen_A09,
    "A10_Hardy_paradox": gen_A10,
    "A11_BC3_chained": lambda: gen_chained(3, sqrt_ref("3*sqrt(3)", 0, 3, 3, TOL10)),
    "A12_BC4_chained": lambda: gen_chained(4, {"kind": "nested_sqrt", "label": "8*cos(pi/8)", "p": "32",
                                                "q": "16", "r": "2", "tolerance": V.rstr(TOL10)}),
    "B01_I3322_L1AB": lambda: gen_i3322("1+AB"),
    "B02_I3322_L2": lambda: gen_i3322("2"),
    "B03_I3322_L3": lambda: gen_i3322("3"),
    "B04_CGLMP3_L1AB": lambda: gen_cglmp(3, "1+AB", sqrt_ref("1+sqrt(11/3)", 1, 1, Fraction(11, 3),
                                                             Fraction(1, 10 ** 7))),
    "B05_CGLMP3_L2": lambda: gen_cglmp(3, "2", sqrt_ref("1+sqrt(11/3)", 1, 1, Fraction(11, 3), Fraction(1, 10 ** 7))),
    "B06_CGLMP4_L1AB": lambda: gen_cglmp(4, "1+AB", None),
    "B07_CGLMP4_L2": lambda: gen_cglmp(4, "2", None),
    "B08_I4422_L1AB": lambda: gen_i4422("1+AB"),
    "B09_I4422_L2": lambda: gen_i4422("2"),
    "B10_I4422_L2AAB": lambda: gen_i4422("2+AAB"),
    "C01_DI_randomness_CHSH_s46_17": lambda: gen_di("C01", Fraction(46, 17)),
    "C02_DI_randomness_CHSH_s14_5": lambda: gen_di("C02", Fraction(14, 5)),
    "C03_DI_randomness_CHSH_s82_29": lambda: gen_di("C03", Fraction(82, 29)),
}


def main(argv):
    ids = argv[1:] or sorted(RECIPES)
    for cid in ids:
        t0 = time.time()
        log("== %s" % cid)
        prob, B, cert, ops, rho, ref, nov, notes = RECIPES[cid]()
        raw, res = build_cert(cid, prob, B, cert, ops, rho, ref, nov, notes)
        write_cert(cid, raw, res, t0)
    with open(os.path.join(HERE, "generation_log.txt"), "a") as fh:
        fh.write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main(sys.argv)
