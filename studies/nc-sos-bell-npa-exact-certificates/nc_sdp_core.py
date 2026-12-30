"""nc_sdp_core.py -- UNTRUSTED numerical helpers (cvxpy/Clarabel, numpy) for generating NC-SOS
certificates.  Uses the trusted verifier's algebra module only to build bases / constraint maps so the
certificate is expressed in exactly the normal forms the verifier recomputes.  Nothing here is trusted:
every certificate is re-checked exactly by verify_nc_sos_bell.py and independent_recheck.py."""
import os
import sys
from fractions import Fraction

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import cvxpy as cp  # noqa: E402
import scipy.sparse as sps  # noqa: E402
import verify_nc_sos_bell as V  # noqa: E402


def site_of(name):
    return name[0]


def gen_words(alg, maxlen):
    """All nonzero normal-form words of reduced length <= maxlen."""
    seen = {(): 0}
    levels = [[()]]
    for L in range(1, maxlen + 1):
        nxt = []
        for w in levels[-1]:
            for l in range(len(alg.names)):
                r = alg.reduce(w + (l,))
                if r is None or len(r) != L or r in seen:
                    continue
                seen[r] = L
                nxt.append(r)
        levels.append(nxt)
    out = []
    for lv in levels:
        out.extend(sorted(lv))
    return out


def site_profile(alg, w):
    prof = {}
    for l in w:
        s = site_of(alg.names[l])
        prof[s] = prof.get(s, 0) + 1
    return prof


def basis_for(alg, spec):
    """spec: '1', '2', '3', '1+AB' (one letter per distinct site, any #sites <= 2),
    '1+AB+AC+BC', '2+AAB+ABB', or explicit list of name-lists."""
    if isinstance(spec, list):
        return [alg.reduce(alg.parse_word(x)) for x in spec]
    if spec in ("1", "2", "3"):
        return gen_words(alg, int(spec))
    if spec in ("1+AB", "1+AB+AC+BC"):
        out = []
        for w in gen_words(alg, 2):
            prof = site_profile(alg, w)
            if all(v == 1 for v in prof.values()):
                out.append(w)
        return out
    if spec == "1+AB+E":
        out = []
        for w in gen_words(alg, 3):
            prof = site_profile(alg, w)
            if all(v == 1 for v in prof.values()) and (len(w) <= 2 or "E" in prof):
                out.append(w)
        return out
    if spec == "1+AB+ABC":
        out = []
        for w in gen_words(alg, 3):
            prof = site_profile(alg, w)
            if all(v == 1 for v in prof.values()):
                out.append(w)
        return out
    if spec == "2+AAB":
        out = []
        for w in gen_words(alg, 3):
            prof = site_profile(alg, w)
            if len(w) <= 2 or prof == {"A": 2, "B": 1}:
                out.append(w)
        return out
    if spec == "2+AAB+ABB":
        out = []
        for w in gen_words(alg, 3):
            prof = site_profile(alg, w)
            if len(w) <= 2 or (len(prof) == 2):
                out.append(w)
        return out
    raise ValueError(spec)


class Structure:
    """Map every ordered pair (a,b) to the class representative of red(m_a^+ m_b)."""

    def __init__(self, alg, basis):
        self.alg, self.basis = alg, basis
        m = len(basis)
        self.m = m
        self.word = {}
        reps = {}
        self.rep_of = {}
        for a in range(m):
            for b in range(m):
                w = alg.reduce(tuple(reversed(basis[a])) + basis[b])
                self.word[(a, b)] = w
                if w is None:
                    continue
                if w not in self.rep_of:
                    wa = alg.adjoint(w)
                    r = min(w, wa, key=lambda t: (len(t), t))
                    self.rep_of[w] = r
                    self.rep_of[wa] = r
                    reps[r] = True
        self.reps = sorted(reps, key=lambda t: (len(t), t))
        self.rep_index = {r: i for i, r in enumerate(self.reps)}
        # ordered pairs whose word equals the representative itself
        self.groups = {r: [] for r in self.reps}
        for (a, b), w in self.word.items():
            if w is not None and w == self.rep_of[w]:
                self.groups[w].append((a, b))

    def A_matrix(self):
        rows, cols, vals = [], [], []
        m = self.m
        for r, prs in self.groups.items():
            i = self.rep_index[r]
            for (a, b) in prs:
                rows.append(i)
                cols.append(a * m + b)
                vals.append(1.0)
        return sps.csr_matrix((vals, (rows, cols)), shape=(len(self.reps), m * m))

    def target_vector(self, poly):
        """Coefficients of a Hermitian polynomial on the class representatives (KeyError if a word of the
        polynomial is not representable)."""
        v = np.zeros(len(self.reps))
        for w, c in poly.items():
            r = self.rep_of.get(w)
            if r is None:
                raise KeyError("word %s not representable" % (self.alg.word_names(w),))
            if w == r:
                v[self.rep_index[r]] = float(c)
        return v


def solve_sdp(prob, basis, extras=(), U_fixed=None, maximize_margin=False, solver="CLARABEL", verbose=False,
              z_fixed=None, extra_tol=1e-11, max_iter=400, K=None):
    """SOS dual: U*1 - B + sum_j z_j E_j = sum Q_ab m_a^+ m_b, Q >= 0 (Q = K R K^T if K given).
    extras: list of Hermitian polynomials E_j with free real multipliers z_j."""
    alg = prob["alg"]
    st = Structure(alg, basis)
    m = st.m
    A = st.A_matrix()
    Bv = st.target_vector(prob["objective"])
    Evs = [st.target_vector(E) for E in extras]
    e1 = np.zeros(len(st.reps))
    e1[st.rep_index[()]] = 1.0
    if K is None:
        R = cp.Variable((m, m), symmetric=True)
        Q = R
        kdim = m
    else:
        kdim = K.shape[1]
        R = cp.Variable((kdim, kdim), symmetric=True)
        Q = K @ R @ K.T
    cons = []
    U = cp.Variable() if U_fixed is None else U_fixed
    nz = len(extras)
    if z_fixed is not None:
        z = np.array(z_fixed, dtype=float)
    else:
        z = cp.Variable(nz) if nz else None
    rhs = U * e1 - Bv
    for j in range(nz):
        rhs = rhs + z[j] * Evs[j]
    cons.append(A @ cp.vec(Q, order="C") == rhs)
    t = None
    if maximize_margin:
        t = cp.Variable()
        cons.append(R - t * np.eye(kdim) >> 0)
        cons.append(t <= 10)
        obj = cp.Maximize(t)
    else:
        cons.append(R >> 0)
        obj = cp.Minimize(U)
    pr = cp.Problem(obj, cons)
    kw = {}
    if solver == "CLARABEL":
        kw = dict(tol_gap_abs=extra_tol, tol_gap_rel=extra_tol, tol_feas=extra_tol, tol_ktratio=1e-9,
                  max_iter=max_iter, equilibrate_enable=True)
    try:
        pr.solve(solver=solver, verbose=verbose, **kw)
    except Exception:
        pr.solve(solver="SCS", verbose=verbose, eps_abs=1e-10, eps_rel=1e-10, max_iters=200000)
    if R.value is None or pr.status not in ("optimal", "optimal_inaccurate"):
        try:
            pr.solve(solver="SCS", verbose=verbose, eps_abs=1e-10, eps_rel=1e-10, max_iters=200000)
        except Exception:
            pass
    res = dict(status=pr.status, R=R.value, structure=st)
    res["Q"] = R.value if K is None else (K @ R.value @ K.T if R.value is not None else None)
    res["U"] = float(U.value) if U_fixed is None else U_fixed
    if nz == 0:
        res["z"] = np.zeros(0)
    else:
        res["z"] = np.array(z.value).ravel() if z_fixed is None else z
    res["t"] = None if t is None else float(t.value)
    return res


# ---------------------------------------------------------------------------------------------
# exact rounding + class projection
# ---------------------------------------------------------------------------------------------
def to_frac(x, den):
    return Fraction(int(round(x * den)), den)


def exact_project(st, Qf, target):
    """Qf: list of lists of Fractions (symmetric).  target: dict rep-word -> Fraction (exact coefficients
    of U*1 - B + sum mu (C - c) on representatives).  Distribute each class residual uniformly over the
    ordered pairs of the class (keeping symmetry).  Returns new Fraction matrix."""
    m = st.m
    Q = [row[:] for row in Qf]
    for r, prs in st.groups.items():
        cur = sum((Q[a][b] for (a, b) in prs), Fraction(0))
        want = target.get(r, Fraction(0))
        res = want - cur
        if res == 0:
            continue
        if not prs:
            raise ValueError("class without pairs has nonzero target")
        # unordered pairs with multiplicity
        mult = {}
        for (a, b) in prs:
            key = (min(a, b), max(a, b))
            mult[key] = mult.get(key, 0) + 1
        S = sum(mult.values())
        delta = res / S
        for (a, b), _ in mult.items():
            Q[a][b] += delta
            if a != b:
                Q[b][a] = Q[a][b]
    for w in target:
        if w not in st.groups and target[w] != 0:
            raise ValueError("target word not representable")
    return Q


def exact_target(prob, st, U, extras, z):
    alg = prob["alg"]
    T = {}
    V.padd(T, (), Fraction(U))
    for w, c in prob["objective"].items():
        V.padd(T, w, -c)
    for zj, E in zip(z, extras):
        for w, c in E.items():
            V.padd(T, w, zj * c)
    out = {}
    for w, c in T.items():
        r = st.rep_of.get(w)
        if r is None:
            raise ValueError("objective word %s not representable" % alg.word_names(w))
        if w == r:
            out[r] = c
    return out


def round_and_certify(prob, basis, Qnum, U, extras, z, den):
    st = Structure(prob["alg"], basis)
    m = st.m
    Qf = [[to_frac(Qnum[i][j], den) if i <= j else None for j in range(m)] for i in range(m)]
    for i in range(m):
        for j in range(i):
            Qf[i][j] = Qf[j][i]
    T = exact_target(prob, st, U, extras, z)
    Qp = exact_project(st, Qf, T)
    ok, rank, msg = V.rational_psd(Qp)
    return ok, rank, msg, Qp
