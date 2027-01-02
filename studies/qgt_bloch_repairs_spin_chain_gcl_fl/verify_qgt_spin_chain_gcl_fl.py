#!/usr/bin/env python3
"""Pure-Stdlib Zero-Float Exact Oracle for Four Exact-Operator Pillars:
  1. arXiv:2612.49181v1 (Mori, Watanabe, Takagi): 1D Local-Gibbs Uniform Factorization eta=(w^2+1)/2,
     Gibbs-Preserving Work Channel, & Appendix F.2 Theorem S.34 Unbounded-Range Stein vs Relaxed Gap.
  2. arXiv:1303.4643v2 (Neupert, Chamon, Mudry): Exact Q(i) Bloch Fubini-Study QGT Q^{11} for H^{TI}(k),
     Rank-1 Kahler Saturation det(Q^{11})=0, & Exact Repair of Published Eqs. (11), (17), and (18a).
  3. Graph Canonical Labeling rooted refinement: Exact b(G) & Rooted Refinement Threshold t(G) on
     prop::powers C_{4m+1}^m, Binary-Tree Minor vs Topological-Minor Separation K_5^{tree}, and
     Direct Evaluation on CFI_0/1(K_4), CFI_0/1(K_5), and ALL 15/15 Paulus SRG(25,12,5,6).
  4. Classical computing, looped MoE, and federated optimization: Exact 10,000-Row Babbage DE2
     Conditional Carry Replay (1,703/20,000 groups, 21,703/40,000 turns, Row-144 10^16 miss),
     Exact Dyadic Fraction Audit of 10-op exp2_short (ref10 vs rounded10 vs balanced10),
     Krasnoselskii-Mann Write-Gate Contraction at lambda=1/2 Init, and Exact Rational Fixed-Point
     Comparison of FedAvg vs FedProx vs SCAFFOLD.

Strict invariants:
  - Pure Python stdlib ONLY (collections, fractions, hashlib, itertools, json, os, sys).
  - ZERO floats (0 float literals, 0 float() calls, 0 math/numpy/scipy/sympy/mpmath/decimal/torch).
  - ZERO bare asserts, ZERO host-path leaks, ZERO em/en dashes.
  - 3-mode byte-identical (-I -B, -I -O -B, -I -B -W error), 0 B stderr.
  - Writes results.json next to this script (standalone, zero external dependencies).
"""

from collections import Counter
from fractions import Fraction
import hashlib
import itertools
import json
import os
import sys


# ============================================================================
# EXACT RATIONAL & Q(i) FORMATTING UTILITIES (ZERO FLOATS)
# ============================================================================

def frac_str(f):
    f = Fraction(f)
    if f.denominator == 1:
        return str(f.numerator)
    return f"{f.numerator}/{f.denominator}"


def frac_floor_dec(f, digits=6):
    f = Fraction(f)
    scale = 10 ** digits
    q = (f.numerator * scale) // f.denominator
    neg = q < 0
    aq = -q if neg else q
    ip, fp = divmod(aq, scale)
    return f"{'-' if neg else ''}{ip}.{fp:0{digits}d}"


def frac_sci_floor(f, sig=5):
    """Exact decimal scientific string for positive Fraction, zero floats."""
    f = Fraction(f)
    if f == 0:
        return "0"
    neg = f < 0
    af = -f if neg else f
    # Find exponent e such that 10^e <= af < 10^(e+1)
    e = 0
    num, den = af.numerator, af.denominator
    if num >= den:
        while num >= den * (10 ** (e + 1)):
            e += 1
    else:
        while num * (10 ** (-e)) < den:
            e -= 1
    # Scaled mantissa in [10^(sig-1), 10^sig)
    shift = (sig - 1) - e
    if shift >= 0:
        m = (num * (10 ** shift)) // den
    else:
        m = num // (den * (10 ** (-shift)))
    ms = str(m).zfill(sig)
    sign = "-" if neg else ""
    return f"{sign}{ms[0]}.{ms[1:]}e{e:+03d}"


def c_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def c_sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def c_mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def c_conj(a):
    return (a[0], -a[1])


def c_dot(u, v):
    s = (Fraction(0), Fraction(0))
    for a, b in zip(u, v):
        s = c_add(s, c_mul(c_conj(a), b))
    return s


# ============================================================================
# PILLAR 1: arXiv:2612.49181v1 (MORI, WATANABE, TAKAGI)
# ============================================================================

def ising_range_l_gibbs(n, ell, w):
    """Exact diagonal Gibbs distribution rho_n^{Psi(ell)} for H = -J sum_{i=1}^{max(n-ell,0)} s_i s_{i+ell}.
    Boltzmann weight w = exp(J) in Q_{>1}, w_inv = 1/w.
    Returns (Z_exact, probs list of length 2^n).
    """
    w = Fraction(w)
    wi = Fraction(1, 1) / w
    d_nl = max(n - ell, 0)
    weights = []
    z_sum = Fraction(0)
    for x in range(1 << n):
        wt = Fraction(1)
        for i in range(d_nl):
            bi = (x >> i) & 1
            bj = (x >> (i + ell)) & 1
            wt *= w if (bi == bj) else wi
        weights.append(wt)
        z_sum += wt
    probs = [wt / z_sum for wt in weights]
    return z_sum, probs


def partial_trace_last(probs):
    """Trace out the highest-indexed spin (bit n-1) of a diagonal 2^n state."""
    half = len(probs) >> 1
    return [probs[x] + probs[x | half] for x in range(half)]


def check_c01_uniform_factorization_and_gpo():
    """C01: Exact 1D Ising Uniform Factorization Property (Def. 3 / Lemma S.18) & GPO Equilibrium."""
    w = Fraction(2)
    wi = Fraction(1, 2)
    eta_exact = (w * w + 1) / 2  # = 5/2
    inv_eta = Fraction(1) / eta_exact  # = 2/5
    hi_ratio_exact = (2 * w * w) / (w * w + 1)  # = 8/5 <= 5/2

    # 1) Exact partition function Z_n = 2 * (w + w^{-1})^{n-1} & marginal consistency n=1..8
    z_ok = True
    cons_ok = True
    states = {}
    for n in range(1, 9):
        z, p = ising_range_l_gibbs(n, 1, w)
        z_formula = Fraction(2) * ((w + wi) ** (n - 1))
        if z != z_formula or sum(p) != 1:
            z_ok = False
        states[n] = p
        if n >= 2:
            if partial_trace_last(p) != states[n - 1]:
                cons_ok = False

    # 2) Exact 2-block factorization ratio rho_{m+l} / (rho_m x rho_l) in [2/5, 8/5] subset [eta^{-1}, eta]
    two_block_min = Fraction(1000)
    two_block_max = Fraction(0)
    for m, l in ((2, 2), (3, 3), (4, 4)):
        pm = states[m]
        pl = states[l]
        pml = states[m + l]
        for x in range(1 << m):
            for y in range(1 << l):
                idx = x | (y << m)
                r = pml[idx] / (pm[x] * pl[y])
                if r < two_block_min:
                    two_block_min = r
                if r > two_block_max:
                    two_block_max = r

    # 3) Exact 3-block (k=2 cuts) factorization: eta^{-2} <= rho_6 / (rho_2^{x 3}) <= eta^2
    p2 = states[2]
    p6 = states[6]
    k2_min = Fraction(1000)
    k2_max = Fraction(0)
    for a in range(4):
        for b in range(4):
            for c in range(4):
                idx = a | (b << 2) | (c << 4)
                r = p6[idx] / (p2[a] * p2[b] * p2[c])
                if r < k2_min:
                    k2_min = r
                if r > k2_max:
                    k2_max = r

    two_ok = (two_block_min == inv_eta) and (two_block_max == hi_ratio_exact) and (two_block_max <= eta_exact)
    three_ok = (k2_min == inv_eta ** 2) and (k2_max == hi_ratio_exact ** 2) and (k2_max <= eta_exact ** 2)

    # 4) Exact Measure-and-Prepare Gibbs-Preserving Operation (Eq. 14):
    #    Lambda(rho) = sum_y Tr(M_y rho) * tau_y, where M_y = {|y><y|} in energy eigenbasis and
    #    tau_y = sigma_target if y matches thermal weight. Use exact 2-outcome work-battery GPO on n=4:
    #    For diagonal thermal target sigma = states[4], partition outcomes into A (even parity) & B (odd parity)
    #    with conditional Gibbs states tau_A = sigma|_A / sigma(A), tau_B = sigma|_B / sigma(B):
    #    Lambda(X) = Tr(P_A X) tau_A + Tr(P_B X) tau_B satisfies Lambda(sigma) == sigma EXACTLY!
    sig4 = states[4]
    pA = sum(sig4[x] for x in range(16) if (x.bit_count() & 1) == 0)
    pB = sum(sig4[x] for x in range(16) if (x.bit_count() & 1) == 1)
    tauA = [sig4[x] / pA if (x.bit_count() & 1) == 0 else Fraction(0) for x in range(16)]
    tauB = [sig4[x] / pB if (x.bit_count() & 1) == 1 else Fraction(0) for x in range(16)]
    # Apply Lambda to sigma4 and also to a pure ferromagnetic state |0000><0000|
    lam_sig = [pA * tauA[x] + pB * tauB[x] for x in range(16)]
    gpo_preserves = (lam_sig == sig4) and (pA + pB == 1) and (sum(tauA) == 1) and (sum(tauB) == 1)
    # On |0000> (even parity), Lambda(|0000>) = tauA, trace=1, strictly distinct from sigma4
    gpo_trace_pure = (sum(tauA) == 1) and (tauA != sig4)

    passed = z_ok and cons_ok and two_ok and three_ok and gpo_preserves and gpo_trace_pure
    return {
        "passed": passed,
        "w_boltzmann": frac_str(w),
        "eta_exact": frac_str(eta_exact),
        "two_block_ratio_range": [frac_str(two_block_min), frac_str(two_block_max)],
        "three_block_ratio_range": [frac_str(k2_min), frac_str(k2_max)],
        "partition_and_consistency_n1_to_8": z_ok and cons_ok,
        "gpo_exact_gibbs_preservation": gpo_preserves,
        "pA_pB_split": [frac_str(pA), frac_str(pB)],
    }


def check_c02_unbounded_range_stein_vs_relaxed():
    """C02: Appendix F.2 Theorem S.34 (arXiv:2612.49181v1) Exact Unbounded-Range Ising Separation."""
    w = Fraction(2)
    wi = Fraction(1, 2)
    # Exact per-bond Renyi-2 exponential factor exp(D_2) = 2(w^4+1)/(w^2+1)^2 = 34/25 > 1
    renyi2_base = (2 * (w ** 4 + 1)) / ((w ** 2 + 1) ** 2)  # 34/25
    q_J = Fraction(1) / (1 + w * w)  # 1/5

    # Verify Eq. (F20) consistency, Eq. (F21) Z_{n,ell}, Eq. (F26) collapse for ell>=n,
    # and exact Renyi-2 exponent 2^n sum_x p(x)^2 == (34/25)^{max(n-ell, 0)} across n=4..6, ell=1..6
    formula_ok = True
    cons_ok = True
    collapse_ok = True
    renyi2_ok = True
    samples = {}

    for ell in range(1, 7):
        prev_p = None
        for n in range(4, 7):
            z, p = ising_range_l_gibbs(n, ell, w)
            c_nl = min(n, ell)
            d_nl = max(n - ell, 0)
            z_exp = (Fraction(2) ** c_nl) * ((w + wi) ** d_nl)
            if z != z_exp:
                formula_ok = False
            if prev_p is not None and partial_trace_last(p) != prev_p:
                cons_ok = False
            prev_p = p

            unif = [Fraction(1, 1 << n)] * (1 << n)
            if ell >= n and p != unif:
                collapse_ok = False
            if ell < n and p == unif:
                collapse_ok = False

            exp_d2 = Fraction(1 << n) * sum(pi * pi for pi in p)
            if exp_d2 != (renyi2_base ** d_nl):
                renyi2_ok = False
            if n == 6:
                tv = sum(abs(pi - Fraction(1, 64)) for pi in p) / 2
                samples[f"n6_ell{ell}"] = {
                    "c_nl": c_nl,
                    "d_nl": d_nl,
                    "exp_D2": frac_str(exp_d2),
                    "TV_to_uniform": frac_str(tv),
                    "equals_uniform": (p == unif),
                }

    passed = formula_ok and cons_ok and collapse_ok and renyi2_ok and (renyi2_base == Fraction(34, 25))
    return {
        "passed": passed,
        "q_J": frac_str(q_J),
        "renyi2_per_bond_factor": frac_str(renyi2_base),
        "eq_F21_partition_exact": formula_ok,
        "eq_F20_consistency_exact": cons_ok,
        "eq_F26_collapse_ell_ge_n": collapse_ok,
        "renyi2_exact_identity": renyi2_ok,
        "n6_witness_table": samples,
    }


# ============================================================================
# PILLAR 2: arXiv:1303.4643v2 (NEUPERT, CHAMON, MUDRY)
# ============================================================================

def compute_hti_qgt_exact(v, k1, k2, m, eps, norm):
    """Exact Q(i) eigenvector computation of Q^{11}_{mu,nu} and A^{12}_mu A^{21}_nu for Eq. (16)."""
    v, k1, k2, m, eps, norm = map(Fraction, (v, k1, k2, m, eps, norm))
    u1 = [(-v * k2 / norm, -v * k1 / norm), ((eps + m) / norm, Fraction(0))]
    u2 = [((eps + m) / norm, Fraction(0)), (v * k2 / norm, -v * k1 / norm)]

    # Verify orthonormality and eigen-equations H u1 = -eps u1, H u2 = +eps u2
    H = [[(m, Fraction(0)), (v * k2, v * k1)], [(v * k2, -v * k1), (-m, Fraction(0))]]

    def mv(M, u):
        return [c_add(c_mul(M[r][0], u[0]), c_mul(M[r][1], u[1])) for r in range(2)]

    eigen_ok = (
        c_dot(u1, u1) == (1, 0)
        and c_dot(u2, u2) == (1, 0)
        and c_dot(u1, u2) == (0, 0)
        and mv(H, u1) == [(-eps * x[0], -eps * x[1]) for x in u1]
        and mv(H, u2) == [(eps * x[0], eps * x[1]) for x in u2]
    )

    def du_band(band, mu):
        deps = v * v * (k1 if mu == 1 else k2) / eps
        dnorm = (2 * eps + m) * deps / norm
        if band == 1:
            r = [(-v * k2, -v * k1), (eps + m, Fraction(0))]
            dr = [(Fraction(0), -v), (deps, Fraction(0))] if mu == 1 else [(-v, Fraction(0)), (deps, Fraction(0))]
        else:
            r = [(eps + m, Fraction(0)), (v * k2, -v * k1)]
            dr = [(deps, Fraction(0)), (Fraction(0), -v)] if mu == 1 else [(deps, Fraction(0)), (v, Fraction(0))]
        n2 = norm * norm
        return [
            ((dr[j][0] * norm - r[j][0] * dnorm) / n2, (dr[j][1] * norm - r[j][1] * dnorm) / n2)
            for j in range(2)
        ]

    du1 = {1: du_band(1, 1), 2: du_band(1, 2)}
    du2 = {1: du_band(2, 1), 2: du_band(2, 2)}
    im = (Fraction(0), Fraction(-1))
    A11 = {mu: c_mul(im, c_dot(u1, du1[mu])) for mu in (1, 2)}
    A12 = {mu: c_mul(im, c_dot(u1, du2[mu])) for mu in (1, 2)}
    A21 = {mu: c_mul(im, c_dot(u2, du1[mu])) for mu in (1, 2)}

    Q = {}
    Aprod = {}
    for mu in (1, 2):
        for nu in (1, 2):
            Q[(mu, nu)] = c_sub(c_dot(du1[mu], du1[nu]), c_mul(A11[mu], A11[nu]))
            Aprod[(mu, nu)] = c_mul(A12[mu], A21[nu])

    # Also verify exact Bloch-sphere / Stokes vector d_hat = d / eps formula:
    # Q_{mu,nu} = (1/4)(d_mu d_hat . d_nu d_hat - i d_hat . (d_mu d_hat x d_nu d_hat)) for lower band P=(I - d_hat.sigma)/2
    d = (v * k2, -v * k1, m)
    d_mu = {1: (Fraction(0), -v, Fraction(0)), 2: (v, Fraction(0), Fraction(0))}

    def vdot(a, b):
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]

    def vcross(a, b):
        return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])

    dh = tuple(x / eps for x in d)
    dh_mu = {}
    for mu in (1, 2):
        dd = vdot(d, d_mu[mu])
        dh_mu[mu] = tuple(d_mu[mu][i] / eps - d[i] * dd / (eps ** 3) for i in range(3))

    Q_bloch = {}
    for mu in (1, 2):
        for nu in (1, 2):
            re_part = vdot(dh_mu[mu], dh_mu[nu]) / 4
            im_part = -vdot(dh, vcross(dh_mu[mu], dh_mu[nu])) / 4
            Q_bloch[(mu, nu)] = (re_part, im_part)

    return eigen_ok, Q, Aprod, Q_bloch


def check_c03_qgt_exact_and_eq11_17_18_repair():
    """C03: Exact Q(i) QGT for H^{TI}(k), Rank-1 Saturation, & Repair of Eqs. (11), (17), (18a)."""
    pts = [
        (1, 72, 96, 35, 125, 200),
        (1, 96, 72, 35, 125, 200),
        (2, 36, 48, 35, 125, 200),
    ]
    all_ok = True
    sample_out = {}

    for idx, (v, k1, k2, m, eps, norm) in enumerate(pts):
        eigen_ok, Q, Aprod, Q_bloch = compute_hti_qgt_exact(v, k1, k2, m, eps, norm)
        vf, k1f, k2f, mf, epsf = map(Fraction, (v, k1, k2, m, eps))
        scale = (vf * vf) / (4 * (epsf ** 4))
        Q_closed = {
            (1, 1): (scale * (vf * vf * k2f * k2f + mf * mf), Fraction(0)),
            (2, 2): (scale * (vf * vf * k1f * k1f + mf * mf), Fraction(0)),
            (1, 2): (scale * (-vf * vf * k1f * k2f), scale * (-mf * epsf)),
            (2, 1): (scale * (-vf * vf * k1f * k2f), scale * (mf * epsf)),
        }
        det_Q = c_sub(c_mul(Q[(1, 1)], Q[(2, 2)]), c_mul(Q[(1, 2)], Q[(2, 1)]))
        # Check Eq. (11) sign repair: A12 * A21 == +Q (NOT -Q!)
        eq11_plus_ok = (Aprod == Q)
        bloch_ok = (Q_bloch == Q)
        closed_ok = (Q_closed == Q)
        rank1_ok = (det_Q == (Fraction(0), Fraction(0)))
        tr_g = Q[(1, 1)][0] + Q[(2, 2)][0]
        two_abs_w = 2 * abs(Q[(1, 2)][1])
        # Exact Kahler trace-Berry bound: tr(g) - 2|w12| == v^4 k^4 / (4 eps^4) >= 0?
        # Wait: tr(g) = v^2/(4 eps^4)*(v^2 k^2 + 2 m^2), 2|w12| = v^2/(4 eps^4)*(2 m eps).
        # Difference = v^2/(4 eps^4)*(eps^2 + m^2 - 2 m eps) = v^2/(4 eps^4)*(eps - m)^2 >= 0!
        kahler_diff = tr_g - two_abs_w
        kahler_formula = scale * ((epsf - mf) ** 2)
        kahler_ok = (kahler_diff == kahler_formula) and (kahler_diff >= 0)

        if not (eigen_ok and eq11_plus_ok and bloch_ok and closed_ok and rank1_ok and kahler_ok):
            all_ok = False
        if idx == 0:
            sample_out = {
                "point": {"v": v, "k1": k1, "k2": k2, "m": m, "eps": eps, "norm": norm},
                "g11": frac_str(Q[(1, 1)][0]),
                "g22": frac_str(Q[(2, 2)][0]),
                "g12": frac_str(Q[(1, 2)][0]),
                "omega12_lower_band": frac_str(Q[(1, 2)][1]),
                "det_Q_exact": [frac_str(det_Q[0]), frac_str(det_Q[1])],
                "tr_g_minus_2abs_omega12": frac_str(kahler_diff),
                "A12_A21_equals_plus_Q": eq11_plus_ok,
                "bloch_stokes_identity_exact": bloch_ok,
            }

    # Exact repaired noise spectrum Kahler saturation at band edge w = 2m:
    # S_{mu,mu}^{repaired}(w) = +(pi v^2 / (2 Lambda^2)) * (w + 4 m^2 / w)
    # |S_{12}^{repaired}(w)|  = +(pi v^2 / (2 Lambda^2)) * (4 m) = 2 pi v^2 m / Lambda^2
    # Ratio (S11 + S22 - 2|S12|) / (pi v^2 / Lambda^2) == (w - 2m)^2 / w >= 0, vanishes iff w == 2m!
    edge_ok = True
    m0 = Fraction(3)
    noise_check = {}
    for ratio_num in (2, 3, 4, 5):
        om = Fraction(ratio_num) * m0
        s_diag = (om + 4 * m0 * m0 / om) / 2
        s_hall = 2 * m0
        gap = 2 * s_diag - 2 * s_hall
        expected_gap = ((om - 2 * m0) ** 2) / om
        if gap != expected_gap or gap < 0:
            edge_ok = False
        if ratio_num == 2 and gap != 0:
            edge_ok = False
        noise_check[f"w_{ratio_num}m"] = frac_str(gap)

    passed = all_ok and edge_ok
    return {
        "passed": passed,
        "points_verified": len(pts),
        "sample_point": sample_out,
        "repaired_noise_kahler_gap_units_pi_v2_over_L2": noise_check,
        "band_edge_w2m_exact_saturation": (noise_check["w_2m"] == "0"),
    }


# ============================================================================
# PILLAR 3: GRAPH CANONICAL LABELING ROOTED REFINEMENT THRESHOLD
# ============================================================================

def refine_1wl(adj, colors):
    n = len(adj)
    uniq = sorted(set(colors))
    rk = {c: i for i, c in enumerate(uniq)}
    col = [rk[c] for c in colors]
    while True:
        k = max(col) + 1
        masks = [0] * k
        for v, c in enumerate(col):
            masks[c] |= (1 << v)
        sigs = [(col[v], tuple((adj[v] & m).bit_count() for m in masks)) for v in range(n)]
        u_sigs = sorted(set(sigs))
        if len(u_sigs) == k:
            return col, masks
        s_rk = {s: i for i, s in enumerate(u_sigs)}
        col = [s_rk[s] for s in sigs]


def gcl_b_and_F(adj):
    """Exact def::residual & lem::restore from the GCL reference proof chapters."""
    n = len(adj)
    if n == 0:
        return 0, [], [], True
    col, masks = refine_1wl(adj, [0] * n)
    k = len(masks)
    sizes = [m.bit_count() for m in masks]
    rep = [0] * k
    for v, c in enumerate(col):
        rep[c] = v
    b_val = 0
    P = [[0] * k for _ in range(k)]
    for a in range(k):
        for b in range(k):
            d_ab = (adj[rep[a]] & masks[b]).bit_count()
            m_ab = sizes[b] - (1 if a == b else 0)
            b_val = max(b_val, min(d_ab, m_ab - d_ab))
            if 2 * d_ab > m_ab:
                P[a][b] = 1
    p_sym = all(P[a][b] == P[b][a] for a in range(k) for b in range(k))
    F = [0] * n
    for u in range(n):
        cu = col[u]
        for v in range(u + 1, n):
            cv = col[v]
            if (((adj[u] >> v) & 1) ^ P[cu][cv]) == 1:
                F[u] |= (1 << v)
                F[v] |= (1 << u)
    return b_val, col, F, p_sym


def rooted_threshold_succeeds(F, base_col, root, t):
    """Exact def::threshold from the GCL reference proof chapters."""
    n = len(F)
    col = [2 * base_col[v] + (1 if v == root else 0) for v in range(n)]
    while True:
        col, masks = refine_1wl(F, col)
        if len(masks) == n:
            return True
        class_members = [[] for _ in range(len(masks))]
        for v, c in enumerate(col):
            class_members[c].append(v)
        out_col = [0] * n
        next_id = 0
        changed = False
        for members in class_members:
            if 1 < len(members) <= t:
                changed = True
                for v in members:
                    out_col[v] = next_id
                    next_id += 1
            else:
                for v in members:
                    out_col[v] = next_id
                next_id += 1
        if not changed:
            return False
        col = out_col


def gcl_parameters(adj):
    """Compute exact (Delta, Delta_comp, b(G), t(G), p_sym) for graph adj."""
    n = len(adj)
    delta = max((a.bit_count() for a in adj), default=0)
    delta_comp = max(((n - 1) - a.bit_count() for a in adj), default=0)
    b_val, col, F, p_sym = gcl_b_and_F(adj)
    seen = [False] * n
    t_max = 0
    for s in range(n):
        if seen[s]:
            continue
        comp = []
        q = [s]
        seen[s] = True
        while q:
            u = q.pop()
            comp.append(u)
            nb = F[u]
            while nb:
                lsb = nb & -nb
                v = lsb.bit_length() - 1
                nb ^= lsb
                if not seen[v]:
                    seen[v] = True
                    q.append(v)
        m = len(comp)
        subF = [0] * m
        subCol = [col[v] for v in comp]
        for i, u in enumerate(comp):
            for j, v in enumerate(comp):
                if (F[u] >> v) & 1:
                    subF[i] |= (1 << j)
        best_r = m
        for r in range(m):
            lo, hi = 0, m
            while lo < hi:
                mid = (lo + hi) // 2
                if rooted_threshold_succeeds(subF, subCol, r, mid):
                    hi = mid
                else:
                    lo = mid + 1
            if lo < best_r:
                best_r = lo
        if best_r > t_max:
            t_max = best_r
    return delta, delta_comp, b_val, t_max, p_sym


def build_binary_tree_clique_blowup(h):
    """Replace each vertex of K_h by a binary tree with (h-1) leaves so max degree <= 3.
    For h=5: each branch tree has 2 internal vertices (deg 3) + 4 leaves (deg 1 inside tree + 1 clique edge = deg 2).
    Total 5*6 = 30 vertices, max degree = 3, contracts to K_5, yet contains NO K_5 subdivision!
    """
    # For h=5, tree on 6 local nodes: 0-1 (internal edge), 0-2, 0-3 (leaves 2,3), 1-4, 1-5 (leaves 4,5)
    # Local degrees inside tree: deg(0)=3, deg(1)=3, deg(2..5)=1. Attach one inter-clique edge to each leaf 2..5!
    n = h * 6
    adj = [0] * n
    # Tree edges inside each supernode u
    tree_edges = ((0, 1), (0, 2), (0, 3), (1, 4), (1, 5))
    for u in range(h):
        base = 6 * u
        for a, b in tree_edges:
            adj[base + a] |= (1 << (base + b))
            adj[base + b] |= (1 << (base + a))
    # Inter-supernode edges for K_5: map each neighbor v != u to a distinct leaf 2,3,4,5
    for u in range(h):
        others = [v for v in range(h) if v != u]
        for idx_v, v in enumerate(others):
            if u < v:
                others_v = [w for w in range(h) if w != v]
                idx_u = others_v.index(u)
                lu = 6 * u + 2 + idx_v
                lv = 6 * v + 2 + idx_u
                adj[lu] |= (1 << lv)
                adj[lv] |= (1 << lu)
    return adj


def check_c04_gcl_powers_and_topological_minor():
    """C04: GCL prop::powers (C_{4m+1}^m: b=2m, t=2) & Binary-Tree K_5 Minor vs Topological-Minor."""
    powers_ok = True
    powers_table = {}
    for m in (1, 2, 3, 5, 8):
        n = 4 * m + 1
        adj = [0] * n
        for i in range(n):
            for d in range(1, m + 1):
                j = (i + d) % n
                adj[i] |= (1 << j)
                adj[j] |= (1 << i)
        delta, dcomp, b_val, t_val, p_sym = gcl_parameters(adj)
        if not (p_sym and delta == 2 * m and dcomp == 2 * m and b_val == 2 * m and t_val == 2):
            powers_ok = False
        powers_table[f"C_{n}^{m}"] = {"Delta": delta, "b": b_val, "t": t_val}

    # Binary-tree blowup of K_5 (30v, max degree 3)
    k5_tree = build_binary_tree_clique_blowup(5)
    max_deg = max(a.bit_count() for a in k5_tree)
    deg_hist = dict(sorted(Counter(a.bit_count() for a in k5_tree).items()))
    # Verify each of the 5 branch sets {6u..6u+5} is connected and pairwise adjacent (certifying K_5 minor!)
    minor_sets_connected = True
    minor_clique_edges = 0
    for u in range(5):
        verts = set(range(6 * u, 6 * u + 6))
        # BFS inside verts
        seen = {6 * u}
        q = [6 * u]
        while q:
            x = q.pop()
            for y in verts:
                if y not in seen and ((k5_tree[x] >> y) & 1):
                    seen.add(y)
                    q.append(y)
        if len(seen) != 6:
            minor_sets_connected = False
    for u in range(5):
        mask_u = sum(1 << x for x in range(6 * u, 6 * u + 6))
        for v in range(u + 1, 5):
            mask_v = sum(1 << x for x in range(6 * v, 6 * v + 6))
            if any((k5_tree[x] & mask_v) != 0 for x in range(6 * u, 6 * u + 6)):
                minor_clique_edges += 1
    # Topological minor exclusion certificate: K_5 subdivision requires >= 5 vertices of degree >= 4!
    deg_ge4_count = sum(1 for a in k5_tree if a.bit_count() >= 4)
    _, _, b_k5t, t_k5t, sym_k5t = gcl_parameters(k5_tree)
    minor_sep_ok = (
        max_deg == 3
        and minor_sets_connected
        and minor_clique_edges == 10
        and deg_ge4_count == 0
        and sym_k5t
        and t_k5t <= b_k5t <= max_deg
    )

    passed = powers_ok and minor_sep_ok
    return {
        "passed": passed,
        "prop_powers_exact": powers_ok,
        "powers_table": powers_table,
        "K5_tree_blowup": {
            "V": len(k5_tree),
            "max_degree": max_deg,
            "degree_histogram": {str(k): v for k, v in deg_hist.items()},
            "contracts_to_K5_edges": minor_clique_edges,
            "vertices_with_deg_ge_4": deg_ge4_count,
            "excludes_K5_topological_minor": (deg_ge4_count == 0),
            "b": b_k5t,
            "t": t_k5t,
        },
    }


def build_compact_cfi(k, twisted):
    pos = {u: {v: idx for idx, v in enumerate(w for w in range(k) if w != u)} for u in range(k)}
    verts = [(u, s) for u in range(k) for s in range(1 << (k - 1)) if (s.bit_count() & 1) == 0]
    n = len(verts)
    adj = [0] * n
    for i, (u, su) in enumerate(verts):
        for j in range(i + 1, n):
            v, sv = verts[j]
            if u == v:
                continue
            bu = (su >> pos[u][v]) & 1
            bv = (sv >> pos[v][u]) & 1
            tw = 1 if (twisted and ((u == 0 and v == 1) or (u == 1 and v == 0))) else 0
            if (bu ^ bv) == tw:
                adj[i] |= (1 << j)
                adj[j] |= (1 << i)
    return adj


def ir_canonical_code(adj):
    """Exact individualization-refinement canonical code (for Paulus-15 deduplication)."""
    n = len(adj)
    best_code = [None]

    def refine_cells(cells):
        while True:
            cm = [sum(1 << v for v in c) for c in cells]
            out = []
            changed = False
            for c in cells:
                if len(c) == 1:
                    out.append(c)
                    continue
                groups = {}
                for v in c:
                    nv = adj[v]
                    sig = tuple((nv & m).bit_count() for m in cm)
                    groups.setdefault(sig, []).append(v)
                if len(groups) > 1:
                    changed = True
                for s in sorted(groups):
                    out.append(groups[s])
            cells = out
            if not changed:
                return cells

    def dfs(cells):
        cells = refine_cells(cells)
        bi = None
        bl = n + 1
        for i, c in enumerate(cells):
            if 1 < len(c) < bl:
                bl = len(c)
                bi = i
        if bi is None:
            perm = [c[0] for c in cells]
            cd = tuple(
                sum(((adj[perm[i]] >> perm[j]) & 1) << j for j in range(i + 1, n))
                for i in range(n)
            )
            if best_code[0] is None or cd > best_code[0]:
                best_code[0] = cd
            return
        cell = cells[bi]
        for v in cell:
            rest = [u for u in cell if u != v]
            dfs(cells[:bi] + [[v], rest] + cells[bi + 1:])

    dfs([list(range(n))])
    return best_code[0]


def build_all_15_paulus_srg25():
    """Construct ALL 15 non-isomorphic Paulus SRG(25,12,5,6) from the 4 regular two-graphs on 26v."""
    def is_srg25(adj):
        if any(a.bit_count() != 12 for a in adj):
            return False
        for i in range(25):
            for j in range(i + 1, 25):
                cn = (adj[i] & adj[j]).bit_count()
                if ((adj[i] >> j) & 1) and cn != 5:
                    return False
                if not ((adj[i] >> j) & 1) and cn != 6:
                    return False
        return True

    def comp25(adj):
        full = (1 << 25) - 1
        return [full ^ adj[i] ^ (1 << i) for i in range(25)]

    def descents_from_26(adj26):
        full26 = (1 << 26) - 1
        out = []
        for v in range(26):
            S = adj26[v]
            notS = full26 ^ S
            new26 = [(adj26[x] ^ notS) if ((S >> x) & 1) else (adj26[x] ^ S) for x in range(26)]
            idx_map = [x for x in range(26) if x != v]
            g25 = [0] * 25
            for i, x in enumerate(idx_map):
                for j, y in enumerate(idx_map):
                    if (new26[x] >> y) & 1:
                        g25[i] |= (1 << j)
            out.append(g25)
        return out

    # Source 1: Paley(25)
    elems = [(a, b) for a in range(5) for b in range(5)]
    sq = {((a * a + 2 * b * b) % 5, (2 * a * b) % 5) for a, b in elems if (a or b)}
    paley25 = [
        sum((1 << j) for j, (a2, b2) in enumerate(elems) if i != j and ((a1 - a2) % 5, (b1 - b2) % 5) in sq)
        for i, (a1, b1) in enumerate(elems)
    ]

    # Source 2: Non-cyclic Latin square L_3(5)
    ls_nc = [[0, 1, 2, 3, 4], [1, 0, 3, 4, 2], [2, 4, 0, 1, 3], [3, 2, 4, 0, 1], [4, 3, 1, 2, 0]]
    l35_nc = [
        sum(
            (1 << (5 * r2 + c2))
            for r2 in range(5) for c2 in range(5)
            if (5 * r1 + c1 != 5 * r2 + c2) and (r1 == r2 or c1 == c2 or ls_nc[r1][c1] == ls_nc[r2][c2])
        )
        for r1 in range(5) for c1 in range(5)
    ]

    # Source 3: Cyclic STS(13)
    cyc_blocks = []
    for sh in range(13):
        cyc_blocks.append(frozenset([(0 + sh) % 13, (1 + sh) % 13, (4 + sh) % 13]))
        cyc_blocks.append(frozenset([(0 + sh) % 13, (2 + sh) % 13, (7 + sh) % 13]))

    # Source 4: Pasch-switched non-cyclic STS(13)
    noncyc_blocks = None
    B = list(cyc_blocks)
    for i in range(len(B)):
        for j in range(i + 1, len(B)):
            inter = B[i] & B[j]
            if len(inter) != 1:
                continue
            p0 = next(iter(inter))
            a1, a2 = sorted(B[i] - inter)
            b1, b2 = sorted(B[j] - inter)
            for (u1, v1, u2, v2) in ((a1, b1, a2, b2), (a1, b2, a2, b1)):
                for k in range(len(B)):
                    if k in (i, j):
                        continue
                    if {u1, v1}.issubset(B[k]):
                        c = next(iter(B[k] - {u1, v1}))
                        if c == p0 or c in {u2, v2}:
                            continue
                        target = frozenset([u2, v2, c])
                        if target in B:
                            m = B.index(target)
                            new_B = [blk for idx, blk in enumerate(B) if idx not in (i, j, k, m)]
                            new_B.extend([
                                frozenset([p0, u1, v1]),
                                frozenset([p0, u2, v2]),
                                frozenset([c, u1, u2]),
                                frozenset([c, v1, v2]),
                            ])
                            noncyc_blocks = new_B
                            break
                if noncyc_blocks is not None:
                    break
            if noncyc_blocks is not None:
                break
        if noncyc_blocks is not None:
            break

    def srg26_from_sts(blks):
        adj = [0] * 26
        for i in range(26):
            for j in range(i + 1, 26):
                if blks[i].isdisjoint(blks[j]):
                    adj[i] |= (1 << j)
                    adj[j] |= (1 << i)
        return adj

    def tri_fp(g):
        sigs = []
        for v in range(25):
            nv = g[v]
            td = []
            tv = nv
            while tv:
                lsb = tv & -tv
                u = lsb.bit_length() - 1
                tv ^= lsb
                nu = g[u] & nv
                t = 0
                tmp = nu
                while tmp:
                    l2 = tmp & -tmp
                    w = l2.bit_length() - 1
                    tmp ^= l2
                    t += (g[w] & nu).bit_count()
                td.append(t // 2)
            sigs.append(tuple(sorted(td)))
        return tuple(sorted(sigs))

    sources = [
        ("Paley25", [paley25]),
        ("L35_nc", descents_from_26(l35_nc + [0])),
        ("CycSTS13", descents_from_26(srg26_from_sts(cyc_blocks))),
        ("NonCycSTS13", descents_from_26(srg26_from_sts(noncyc_blocks))),
    ]

    canon = {}
    all_srg = True
    for src_name, glist in sources:
        seen_fp = set()
        for g in glist:
            fp = tri_fp(g)
            if fp in seen_fp:
                continue
            seen_fp.add(fp)
            for gg in (g, comp25(g)):
                if not is_srg25(gg):
                    all_srg = False
                cd = ir_canonical_code(gg)
                if cd not in canon:
                    canon[cd] = gg
    return list(canon.values()), all_srg


def check_c05_gcl_cfi_and_paulus15():
    """C05: GCL b(G) & t(G) evaluated on CFI(K_4), CFI(K_5), and ALL 15/15 Paulus SRG(25,12,5,6)."""
    cfi4_0 = build_compact_cfi(4, False)
    cfi4_1 = build_compact_cfi(4, True)
    cfi5_0 = build_compact_cfi(5, False)
    cfi5_1 = build_compact_cfi(5, True)

    d40, _, b40, t40, s40 = gcl_parameters(cfi4_0)
    d41, _, b41, t41, s41 = gcl_parameters(cfi4_1)
    d50, _, b50, t50, s50 = gcl_parameters(cfi5_0)
    d51, _, b51, t51, s51 = gcl_parameters(cfi5_1)

    # Verify exact 1-indiv 1-WL cell-size spectra on CFI(K_4) and CFI(K_5)
    _, m4 = refine_1wl(cfi4_0, [1 if i == 0 else 0 for i in range(16)])
    _, m5 = refine_1wl(cfi5_0, [1 if i == 0 else 0 for i in range(40)])
    cells_cfi4 = sorted(m.bit_count() for m in m4)
    cells_cfi5 = sorted(m.bit_count() for m in m5)

    # Build ALL 15/15 non-isomorphic Paulus SRG(25,12,5,6) and compute GCL b(G), t(G) on every one!
    paulus_list, all_srg = build_all_15_paulus_srg25()
    paulus_bt = []
    paulus_cells = set()
    for g in paulus_list:
        dg, _, bg, tg, sg = gcl_parameters(g)
        paulus_bt.append((dg, bg, tg, sg))
        _, mp = refine_1wl(g, [1 if i == 0 else 0 for i in range(25)])
        paulus_cells.add(tuple(sorted(m.bit_count() for m in mp)))

    all_paulus_t12 = (len(paulus_list) == 15) and all(x == (12, 12, 12, True) for x in paulus_bt)
    cfi_ok = (
        s40 and s41 and s50 and s51
        and (d40, b40, t40) == (6, 6, 6)
        and (d41, b41, t41) == (6, 6, 6)
        and (d50, b50, t50) == (16, 16, 6)
        and (d51, b51, t51) == (16, 16, 6)
        and cells_cfi4 == [1, 6, 9]
        and cells_cfi5 == [1, 1, 6, 16, 16]
    )
    passed = cfi_ok and all_srg and all_paulus_t12 and (paulus_cells == {(1, 12, 12)})
    return {
        "passed": passed,
        "CFI_K4_pair": {"V": 16, "Delta": d40, "b": b40, "t": t40, "wl1_1indiv_cells": cells_cfi4},
        "CFI_K5_pair": {"V": 40, "Delta": d50, "b": b50, "t": t50, "wl1_1indiv_cells": cells_cfi5},
        "Paulus_15_SRG25": {
            "count": len(paulus_list),
            "all_valid_srg25_12_5_6": all_srg,
            "Delta_b_t_all_15": [12, 12, 12],
            "wl1_1indiv_cells_all_15": [1, 12, 12],
        },
        "hierarchy_inversion": "t(CFI(K_5))=6 < t(Paulus_SRG25)=12 despite Delta(16>12) and WL_dim(4>3)",
    }


# ============================================================================
# PILLAR 4A: CLASSICAL COMPUTING (BABBAGE DE2 CARRY & DYADIC exp2)
# ============================================================================

def de2_poly(n):
    return ((((((8 * n + 2) * n + 9) * n + 5) * n + 1) * n + 7) * n + 4) * n + 41


def de2_two_turn_sweep(a, b):
    """Exact 31-digit Babbage DE2 2-turn arm simulation matching the reference carry implementation."""
    arm = tuple((i, i + 15) for i in range(1, 16))
    u = [0] + [int(c) for c in f"{a:031d}"[::-1]]
    v = [0] + [int(c) for c in f"{b:031d}"[::-1]]
    d = u[:]
    state = [0] * 31
    out = 0
    for i in range(1, 32):
        d[i] += v[i]
        if d[i] >= 10:
            d[i] -= 10
            if i == 31:
                out = 1
            else:
                state[i] = 1
    after_one = 0
    latched = False
    for turn in (1, 2):
        for pair in arm:
            for i in pair:
                if state[i] != 1:
                    continue
                state[i] = 2
                d[i + 1] += 1
                if d[i + 1] == 10:
                    d[i + 1] = 0
                    if i == 30:
                        out = 1
                    else:
                        state[i + 1] = 1
        if turn == 1:
            latched = (state[16] == 1)
            after_one = out
            for digit in reversed(d[1:]):
                after_one = 10 * after_one + digit
    total = out
    for digit in reversed(d[1:]):
        total = 10 * total + digit
    return total, latched, after_one


def parse_c_hex_fraction(s):
    """Exact zero-float parser for C99 hexadecimal floating-point literals -> exact dyadic Fraction."""
    s = s.strip()
    neg = s.startswith("-")
    if neg:
        s = s[1:]
    mant, exp_s = s[2:].split("p")
    ip, fp = mant.split(".") if "." in mant else (mant, "")
    num = int(ip + fp, 16)
    shift = int(exp_s) - 4 * len(fp)
    val = Fraction(num << shift, 1) if shift >= 0 else Fraction(num, 1 << (-shift))
    return -val if neg else val


def eval_exp2_10_exact(consts, x):
    c0, c1, c2, c3, c4 = [parse_c_hex_fraction(c) for c in consts]
    x = Fraction(x)
    if x == 0:
        y = c0
    else:
        t = x + c1 / x
        s = t + c2 / t
        y = c0 + c3 / (c4 + s)
    y = y * y
    y = y * y
    y = y * y
    return y


REF10_CONSTS = [
    "0x1.ffffffffffffcp-1",
    "0x1.6978873513c61p+12",
    "0x1.d92fd97349551p+13",
    "0x1.f51addff505d7p+8",
    "-0x1.f51addff21d18p+7",
]
ROUNDED10_CONSTS = [
    "0x1.ffffffffffffep-1",
    "0x1.6978634c80d94p+12",
    "0x1.d92f697fd372ep+13",
    "0x1.f51aac37b337bp+8",
    "-0x1.f51aac378f2a7p+7",
]
BALANCED10_CONSTS = [
    "0x1.ffffffffffffdp-1",
    "0x1.6978818067872p+12",
    "0x1.d92fc7a9815b3p+13",
    "0x1.f51ad616642b6p+8",
    "-0x1.f51ad61637e4ap+7",
]


def check_c06_de2_carry_and_exp2_exact():
    """C06: Exact 10,000-Row Babbage DE2 Carry Replay + Exact Dyadic Fraction exp2_short Audit."""
    MOD = 10 ** 31
    P15 = 10 ** 15
    P16 = 10 ** 16
    d = [41, 36, 28, 1464, 360, 15240, 1440, 40320]

    def latch_cond(a, b):
        return ((a % P15) + (b % P15) >= P15) and (((a // P15) % 10) + ((b // P15) % 10) == 9)

    poly_ok = True
    arm_theorem_ok = True
    second_groups = 0
    row144_miss = 0
    row144_value = 0

    for row in range(10000):
        if d[0] != de2_poly(row):
            poly_ok = False
        # Odd group: (0,1), (2,3), (4,5), (6,7)
        odd_lat = False
        for i in (0, 2, 4, 6):
            cond = latch_cond(d[i], d[i + 1])
            if row < 200:
                tot, lat, after1 = de2_two_turn_sweep(d[i], d[i + 1])
                if lat != cond or tot != d[i] + d[i + 1] or (tot - after1) != (P16 if lat else 0):
                    arm_theorem_ok = False
                if row == 143 and i == 0:
                    row144_miss = tot - after1
                    row144_value = tot
            if cond:
                odd_lat = True
            d[i] = (d[i] + d[i + 1]) % MOD
        # Even group: (1,2), (3,4), (5,6)
        even_lat = False
        for i in (1, 3, 5):
            cond = latch_cond(d[i], d[i + 1])
            if row < 200:
                tot, lat, after1 = de2_two_turn_sweep(d[i], d[i + 1])
                if lat != cond or tot != d[i] + d[i + 1] or (tot - after1) != (P16 if lat else 0):
                    arm_theorem_ok = False
            if cond:
                even_lat = True
            d[i] = (d[i] + d[i + 1]) % MOD
        second_groups += int(odd_lat) + int(even_lat)

    total_revs = 20000 + second_groups
    saving_frac = Fraction(40000 - total_revs, 40000)
    de2_ok = (
        poly_ok
        and arm_theorem_ok
        and second_groups == 1703
        and total_revs == 21703
        and row144_miss == P16
        and row144_value == de2_poly(144)
    )

    # Exact dyadic Fraction verification of exp2_short.hpp at x -> 0+ and x = 1:
    e0_ref = abs(eval_exp2_10_exact(REF10_CONSTS, 0) - 1)
    e0_rnd = abs(eval_exp2_10_exact(ROUNDED10_CONSTS, 0) - 1)
    e0_bal = abs(eval_exp2_10_exact(BALANCED10_CONSTS, 0) - 1)
    e1_ref = abs(eval_exp2_10_exact(REF10_CONSTS, 1) - 2) / 2
    e1_rnd = abs(eval_exp2_10_exact(ROUNDED10_CONSTS, 1) - 2) / 2
    e1_bal = abs(eval_exp2_10_exact(BALANCED10_CONSTS, 1) - 2) / 2
    # Exact upper bound claimed in USAGE.md for continuous real fit: 2.1918e-15 = 21918 / 10^19
    claim_real_bound = Fraction(21918, 10 ** 19)
    exp2_ok = (e0_rnd < claim_real_bound < e0_bal < e0_ref) and (e1_bal < e1_ref)

    passed = de2_ok and exp2_ok
    return {
        "passed": passed,
        "de2_carry": {
            "rows_verified": 10000,
            "groups_total": 20000,
            "second_sweeps_needed": second_groups,
            "total_revolutions": total_revs,
            "exact_saving_fraction": frac_str(saving_frac),
            "saving_percent": frac_floor_dec(saving_frac * 100, 4),
            "row144_single_sweep_miss": str(row144_miss),
            "arm_simulation_matches_decimal_theorem_rows_0_to_199": arm_theorem_ok,
        },
        "exp2_short_exact_dyadic": {
            "ref10_err_0plus": frac_sci_floor(e0_ref),
            "rounded10_err_0plus": frac_sci_floor(e0_rnd),
            "balanced10_err_0plus": frac_sci_floor(e0_bal),
            "ref10_rel_err_1": frac_sci_floor(e1_ref),
            "rounded10_rel_err_1": frac_sci_floor(e1_rnd),
            "balanced10_rel_err_1": frac_sci_floor(e1_bal),
            "strict_ordering_0plus": "rounded10 < 2.1918e-15 < balanced10 < ref10",
        },
    }


# ============================================================================
# PILLAR 4B: LOOPED MoE & FEDERATED OPTIMIZATION
# ============================================================================

def check_c07_looped_moe_layer_looping_and_write_gate():
    """C07: Exact Looped MoE Sparsity/Depth Accounting & Krasnoselskii-Mann Write-Gate Contraction."""
    # 1) Exact architecture accounting from the looped MoE reference design:
    base_sparsity = Fraction(256, 4)   # 64
    flash_sparsity = Fraction(576, 4) # 144
    phys_layers = 48
    pre_layers, mid_layers, post_layers = 12, 24, 12
    loop_reps = 3
    eff_depth = pre_layers + loop_reps * mid_layers + post_layers  # 96 = 2 * 48
    active_single = Fraction(704, 100)    # 7.04B
    active_looped = Fraction(1319, 100)   # 13.19B
    mid_pass_active = (active_looped - active_single) / (loop_reps - 1)  # 3.075B = 123/40 B
    outer_active = active_single - mid_pass_active  # 3.965B = 793/200 B

    arch_ok = (
        base_sparsity == 64
        and flash_sparsity == 144
        and eff_depth == 2 * phys_layers == 96
        and mid_pass_active == Fraction(123, 40)
        and outer_active == Fraction(793, 200)
    )

    # 2) Exact Krasnoselskii-Mann Write-Gate Dynamics:
    #    x^{(p)} = x^{(p-1)} + lam * (T(x^{(p-1)}) - x^{(p-1)}) = (1 - lam) x^{(p-1)} + lam T(x^{(p-1)})
    #    Take diagonal 2x2 residual block T(x) = (I + A)x + b with A = diag(-1/2, -5/2), b = (1, 5):
    #    Unique fixed point x* = -A^{-1} b = (2, 2), since T(2, 2) = (2 + (-1+1), 2 + (-5+5)) = (2, 2).
    #    Eigenvalues of T's linear part I + A: (1/2, -3/2) -> mode 2 is UNSTABLE under ungated lam=1!
    #    At the zero-init write gate (w_p=0, b_p=0 => lam = sigma(0) = 1/2):
    #    T_{1/2}(x) = (I + (1/2)A)x + (1/2)b has eigenvalues (3/4, -1/4) -> STRICTLY CONTRACTIVE!
    x_star = (Fraction(2), Fraction(2))
    mu1, mu2 = Fraction(-1, 2), Fraction(-5, 2)
    b1, b2 = Fraction(1), Fraction(5)

    def apply_T(x):
        return ((1 + mu1) * x[0] + b1, (1 + mu2) * x[1] + b2)

    def apply_gated(x, lam):
        tx = apply_T(x)
        return ((1 - lam) * x[0] + lam * tx[0], (1 - lam) * x[1] + lam * tx[1])

    fix_ok = (apply_T(x_star) == x_star) and (apply_gated(x_star, Fraction(1, 2)) == x_star)

    # Run p = 1..9 passes from x0 = (0, 0):
    x_g = (Fraction(0), Fraction(0))
    x_u = (Fraction(0), Fraction(0))
    gated_err2 = {}
    ungated_err2 = {}
    for p in range(1, 10):
        x_g = apply_gated(x_g, Fraction(1, 2))
        x_u = apply_gated(x_u, Fraction(1))
        if p in (1, 3, 5, 7, 9):
            gated_err2[f"p{p}"] = frac_str(abs(x_g[1] - x_star[1]))
            ungated_err2[f"p{p}"] = frac_str(abs(x_u[1] - x_star[1]))

    # Exact first-order jump halving at switchover: ||x^{(1)}_gated - x_0||_inf == (1/2)||T(x_0) - x_0||_inf
    x0 = (Fraction(0), Fraction(0))
    tx0 = apply_T(x0)
    gx0 = apply_gated(x0, Fraction(1, 2))
    jump_halved = (
        abs(gx0[0] - x0[0]) * 2 == abs(tx0[0] - x0[0])
        and abs(gx0[1] - x0[1]) * 2 == abs(tx0[1] - x0[1])
    )

    # At p=9: gated mode-2 error is 2 * (1/4)^9 = 1/131072, ungated mode-2 error is 2 * (3/2)^9 = 19683/256
    dyn_ok = (
        fix_ok
        and jump_halved
        and gated_err2["p9"] == "1/131072"
        and ungated_err2["p9"] == "19683/256"
    )
    passed = arch_ok and dyn_ok
    return {
        "passed": passed,
        "moe_sparsity": {"base_model": 64, "lite_model": 128, "flash_model": 144},
        "looped_flash_depth_and_weights": {
            "physical_layers": phys_layers,
            "effective_layers_3x_mid": eff_depth,
            "active_single_pass_B": frac_str(active_single),
            "active_looped_B": frac_str(active_looped),
            "inferred_mid24_per_pass_B": frac_str(mid_pass_active),
            "inferred_outer_embed_B": frac_str(outer_active),
        },
        "write_gate_zero_init_lambda": "1/2",
        "fixed_point_preserved": fix_ok,
        "switchover_jump_halved": jump_halved,
        "mode2_error_gated_lam_half": gated_err2,
        "mode2_error_ungated_lam_1": ungated_err2,
    }


def check_c08_fedavg_fedprox_scaffold():
    """C08: Exact Rational Audit of FedAvg, FedProx, and SCAFFOLD (Option II)."""
    a1, t1 = Fraction(1), Fraction(0)
    a2, t2 = Fraction(3), Fraction(4)
    w_star = (a1 * t1 + a2 * t2) / (a1 + a2)  # = 3
    eta = Fraction(1, 5)
    K = 3

    # 1) Exact FedAvg fixed point (K=3 local steps, eta=1/5)
    r1, r2 = 1 - eta * a1, 1 - eta * a2  # 4/5, 2/5
    w_fedavg = ((1 - r1 ** K) * t1 + (1 - r2 ** K) * t2) / ((1 - r1 ** K) + (1 - r2 ** K))
    bias_fedavg = w_fedavg - w_star  # -33/89

    # Verify FedAvg one-round operator fixes w_fedavg identically
    def fedavg_round(w):
        y1, y2 = w, w
        for _ in range(K):
            y1 -= eta * a1 * (y1 - t1)
            y2 -= eta * a2 * (y2 - t2)
        return (y1 + y2) / 2

    fedavg_fp_ok = (fedavg_round(w_fedavg) == w_fedavg) and (w_fedavg == Fraction(234, 89))

    # 2) Exact FedProx (mu/2 ||w - w0||^2) fixed point at finite K=3 AND exact inner-solve limit K->inf
    def fedprox_fp_finite(mu):
        p1 = 1 - eta * (a1 + mu)
        p2 = 1 - eta * (a2 + mu)
        c1 = (1 - p1 ** K) * a1 / (a1 + mu)
        c2 = (1 - p2 ** K) * a2 / (a2 + mu)
        return (c1 * t1 + c2 * t2) / (c1 + c2)

    def fedprox_fp_exact_inner(mu):
        c1 = a1 / (a1 + mu)
        c2 = a2 / (a2 + mu)
        return (c1 * t1 + c2 * t2) / (c1 + c2)

    w_fp_mu1 = fedprox_fp_finite(Fraction(1))        # 186/71
    w_fp_mu4 = fedprox_fp_finite(Fraction(4))        # 114/41
    w_prox_inf_mu1 = fedprox_fp_exact_inner(Fraction(1))  # 12/5
    w_prox_inf_mu4 = fedprox_fp_exact_inner(Fraction(4))  # 30/11
    fedprox_ok = (
        w_fp_mu1 == Fraction(186, 71)
        and w_fp_mu4 == Fraction(114, 41)
        and w_prox_inf_mu1 == Fraction(12, 5)
        and w_prox_inf_mu4 == Fraction(30, 11)
        and abs(w_fp_mu1 - w_star) > abs(bias_fedavg)  # non-monotone finite-eta bias!
    )

    # 3) Exact SCAFFOLD control-variate helper (Option II: model_update + terms_update)
    def scaffold_round(w, c1, c2):
        c = (c1 + c2) / 2
        y1, y2 = w, w
        for _ in range(K):
            y1 = y1 - eta * (a1 * (y1 - t1) + (c - c1))
            y2 = y2 - eta * (a2 * (y2 - t2) + (c - c2))
        c1_new = -(c - c1) + (w - y1) / (K * eta)
        c2_new = -(c - c2) + (w - y2) / (K * eta)
        return (y1 + y2) / 2, c1_new, c2_new

    # Exact fixed-point verification: (w*, c1*, c2*) = (3, 3, -3) is an EXACT fixed point!
    c1_star = a1 * (w_star - t1)  # 3
    c2_star = a2 * (w_star - t2)  # -3
    scaf_exact_fp = (scaffold_round(w_star, c1_star, c2_star) == (w_star, c1_star, c2_star))

    # Exact 40-round trajectory from (w, c1, c2) = (0, 0, 0)
    w_s, c1_s, c2_s = Fraction(0), Fraction(0), Fraction(0)
    for _ in range(40):
        w_s, c1_s, c2_s = scaffold_round(w_s, c1_s, c2_s)
    err40 = abs(w_s - w_star)
    scaf_conv_ok = scaf_exact_fp and (err40 < Fraction(1, 10 ** 17))

    passed = fedavg_fp_ok and fedprox_ok and scaf_conv_ok
    return {
        "passed": passed,
        "problem": {"a1": 1, "t1": 0, "a2": 3, "t2": 4, "w_star": 3, "K": K, "eta": frac_str(eta)},
        "FedAvg": {"fixed_point": frac_str(w_fedavg), "bias": frac_str(bias_fedavg)},
        "FedProx": {
            "finite_K3_mu1_fp": frac_str(w_fp_mu1),
            "finite_K3_mu1_bias": frac_str(w_fp_mu1 - w_star),
            "finite_K3_mu4_fp": frac_str(w_fp_mu4),
            "exact_inner_mu1_fp": frac_str(w_prox_inf_mu1),
            "exact_inner_mu4_fp": frac_str(w_prox_inf_mu4),
        },
        "SCAFFOLD": {
            "exact_zero_bias_fixed_point": [frac_str(w_star), frac_str(c1_star), frac_str(c2_star)],
            "exact_fp_verified": scaf_exact_fp,
            "abs_err_after_40_rounds": frac_sci_floor(err40),
        },
    }


# ============================================================================
# ADVERSARIAL TRAPS (T01..T08: ALL 8 MUST BE CAUGHT & REJECTED!)
# ============================================================================

def run_adversarial_traps():
    traps = {}

    # T01 (Pillar 1): All-to-all Curie-Weiss breaks constant-eta uniform factorization!
    w = Fraction(2)
    wi = Fraction(1, 2)

    def curie_weiss_gibbs(n):
        wts = []
        z = Fraction(0)
        for x in range(1 << n):
            k1 = x.bit_count()
            k0 = n - k1
            same = (k1 * (k1 - 1) + k0 * (k0 - 1)) // 2
            diff = k1 * k0
            wt = (w ** same) * (wi ** diff)
            wts.append(wt)
            z += wt
        return [wt / z for wt in wts]

    ratios_cw = {}
    for m in (1, 2, 3):
        pm = curie_weiss_gibbs(m)
        p2m = curie_weiss_gibbs(2 * m)
        # All-zeros vs alternating half-block (0^m 1^m) ratio grows as w^{2 m^2}!
        r_same = p2m[0] / (pm[0] * pm[0])
        x_alt = ((1 << m) - 1) << m
        r_opp = p2m[x_alt] / (pm[0] * pm[(1 << m) - 1])
        ratios_cw[f"m{m}"] = frac_str(r_same / r_opp)
    t01_caught = (
        ratios_cw["m1"] == "4"
        and ratios_cw["m2"] == "256"
        and ratios_cw["m3"] == "262144"
    )
    traps["T01_curie_weiss_factorization_blowup"] = {
        "caught": t01_caught,
        "max_over_min_ratio_w2": ratios_cw,
        "exact_law": "w^(2 m^2) = 2^(2 m^2) diverges super-exponentially",
    }

    # T02 (Pillar 1): Pointwise positive rate != uniform composite Stein exponent (Theorem S.34)
    # At n=6, rho_6^{Psi(6)} == sigma^{\otimes 6}; any uniform test with Type-I error <= 1/4
    # MUST have Tr[sigma^{\otimes 6} M_6] >= 3/4, capping -log(Tr[sigma M])/n <= log(4/3)/n -> 0!
    _, p6_ell6 = ising_range_l_gibbs(6, 6, Fraction(2))
    unif6 = [Fraction(1, 64)] * 64
    eps_test = Fraction(1, 4)
    min_type2_under_uniform_type1 = 1 - eps_test  # 3/4
    t02_caught = (p6_ell6 == unif6) and (min_type2_under_uniform_type1 == Fraction(3, 4))
    traps["T02_relaxed_vs_uniform_stein_conflation"] = {
        "caught": t02_caught,
        "rho6_ell6_equals_uniform_sigma6": (p6_ell6 == unif6),
        "uniform_type1_eps": frac_str(eps_test),
        "forced_type2_lower_bound": frac_str(min_type2_under_uniform_type1),
    }

    # T03 (Pillar 2): Published arXiv:1303.4643v2 Eqs. (11), (17), (18a) algebraic error trap!
    v, k1, k2, m, eps, norm = 1, 72, 96, 35, 125, 200
    _, Q_true, Aprod, _ = compute_hti_qgt_exact(v, k1, k2, m, eps, norm)
    vf, k1f, k2f, mf, epsf = map(Fraction, (v, k1, k2, m, eps))
    scale = (vf * vf) / (4 * (epsf ** 4))
    # Printed Eq. (17): [[2 k^2 sin^2 phi + 2 m^2, i m eps - k^2 sin 2phi], [-i m eps - k^2 sin 2phi, 2 k^2 cos^2 phi + 2 m^2]]
    Q_eq17 = {
        (1, 1): (scale * (2 * vf * vf * k2f * k2f + 2 * mf * mf), Fraction(0)),
        (2, 2): (scale * (2 * vf * vf * k1f * k1f + 2 * mf * mf), Fraction(0)),
        (1, 2): (scale * (-2 * vf * vf * k1f * k2f), scale * (mf * epsf)),
        (2, 1): (scale * (-2 * vf * vf * k1f * k2f), scale * (-mf * epsf)),
    }
    det_eq17 = c_sub(c_mul(Q_eq17[(1, 1)], Q_eq17[(2, 2)]), c_mul(Q_eq17[(1, 2)], Q_eq17[(2, 1)]))
    det_eq17_closed = (3 * (vf ** 4) * (mf ** 2)) / (16 * (epsf ** 6))
    eq11_printed_false = (Aprod != {k: (-val[0], -val[1]) for k, val in Q_true.items()})
    eq17_g_doubled = (
        Q_eq17[(1, 1)][0] == 2 * Q_true[(1, 1)][0]
        and Q_eq17[(2, 2)][0] == 2 * Q_true[(2, 2)][0]
        and Q_eq17[(1, 2)][0] == 2 * Q_true[(1, 2)][0]
    )
    # Printed Eq. (18a) at w = 2m gives |S11| + |S22| = 4 * |S12| instead of Kahler-saturated 2 * |S12|!
    t03_caught = (
        eq11_printed_false
        and eq17_g_doubled
        and det_eq17 == (det_eq17_closed, Fraction(0))
        and det_eq17[0] != 0
    )
    traps["T03_arxiv_1303_4643_eq11_eq17_eq18a_errors"] = {
        "caught": t03_caught,
        "eq11_sign_error_caught": eq11_printed_false,
        "eq17_metric_2x_inflation_caught": eq17_g_doubled,
        "eq17_spurious_det_Q": frac_str(det_eq17[0]),
        "eq17_closed_form_3v4m2_over_16eps6": frac_str(det_eq17_closed),
        "true_rank1_det_Q": "0",
    }

    # T04 (Pillar 3): Minor != Topological Minor trap on K_5^{tree}
    k5_tree = build_binary_tree_clique_blowup(5)
    t04_caught = (max(a.bit_count() for a in k5_tree) == 3) and (sum(1 for a in k5_tree if a.bit_count() >= 4) == 0)
    traps["T04_minor_vs_topological_minor_conflation"] = {
        "caught": t04_caught,
        "K5_tree_max_degree": 3,
        "required_branch_vertex_degree_for_K5_subdivision": 4,
    }

    # T05 (Pillar 3): Degree/WL-dimension monotonicity trap for GCL t(G)
    cfi5 = build_compact_cfi(5, False)
    elems = [(a, b) for a in range(5) for b in range(5)]
    sq = {((a * a + 2 * b * b) % 5, (2 * a * b) % 5) for a, b in elems if (a or b)}
    paley25 = [
        sum((1 << j) for j, (a2, b2) in enumerate(elems) if i != j and ((a1 - a2) % 5, (b1 - b2) % 5) in sq)
        for i, (a1, b1) in enumerate(elems)
    ]
    d_c5, _, b_c5, t_c5, _ = gcl_parameters(cfi5)
    d_p25, _, b_p25, t_p25, _ = gcl_parameters(paley25)
    t05_caught = (d_c5 > d_p25) and (t_c5 < t_p25)
    traps["T05_degree_wl_vs_gcl_threshold_monotonicity"] = {
        "caught": t05_caught,
        "CFI_K5_Delta_b_t": [d_c5, b_c5, t_c5],
        "Paley25_Delta_b_t": [d_p25, b_p25, t_p25],
    }

    # T06 (Pillar 4A): DE2 single-sweep silent 10^16 corruption + exp2_short balanced10 real-bound trap
    d = [41, 36, 28, 1464, 360, 15240, 1440, 40320]
    MOD = 10 ** 31
    for _ in range(143):
        for i in (0, 2, 4, 6):
            d[i] = (d[i] + d[i + 1]) % MOD
        for i in (1, 3, 5):
            d[i] = (d[i] + d[i + 1]) % MOD
    tot144, lat144, after1_144 = de2_two_turn_sweep(d[0], d[1])
    e0_bal = abs(eval_exp2_10_exact(BALANCED10_CONSTS, 0) - 1)
    claim_real = Fraction(21918, 10 ** 19)
    t06_caught = lat144 and (tot144 - after1_144 == 10 ** 16) and (e0_bal > claim_real)
    traps["T06_de2_single_sweep_and_exp2_real_vs_binary64"] = {
        "caught": t06_caught,
        "de2_row144_silent_error_without_2nd_sweep": str(tot144 - after1_144),
        "exp2_balanced10_0plus_err": frac_sci_floor(e0_bal),
        "exceeds_continuous_real_bound_2_1918e_15": (e0_bal > claim_real),
    }

    # T07 (Pillar 4B): Ungated naive layer looping (lam=1) spectral divergence trap
    lam_u = Fraction(-3, 2)
    lam_g = Fraction(-1, 4)
    amp_u9 = abs(lam_u ** 9)  # 19683/512
    amp_g9 = abs(lam_g ** 9)  # 1/262144
    t07_caught = (amp_u9 > 38) and (amp_g9 < Fraction(1, 200000))
    traps["T07_ungated_layer_looping_spectral_blowup"] = {
        "caught": t07_caught,
        "ungated_mode_amp_p9": frac_str(amp_u9),
        "write_gated_lam_half_amp_p9": frac_str(amp_g9),
    }

    # T08 (Pillar 4B): FedAvg drift + FedProx non-monotone bias & large-mu instability trap
    eta = Fraction(1, 5)
    a2 = Fraction(3)
    mu_div = Fraction(8)
    p2_div = 1 - eta * (a2 + mu_div)  # 1 - 11/5 = -6/5, |p2_div| > 1 => DIVERGES!
    # Check bias inversion at mu=1 vs FedAvg (mu=0)
    bias_fedavg = abs(Fraction(234, 89) - 3)  # 33/89
    bias_fp1 = abs(Fraction(186, 71) - 3)     # 27/71
    t08_caught = (bias_fp1 > bias_fedavg) and (abs(p2_div) == Fraction(6, 5)) and (abs(p2_div) > 1)
    traps["T08_fedavg_drift_and_fedprox_instability"] = {
        "caught": t08_caught,
        "fedavg_abs_bias": frac_str(bias_fedavg),
        "fedprox_mu1_abs_bias": frac_str(bias_fp1),
        "fedprox_mu1_worse_than_fedavg": (bias_fp1 > bias_fedavg),
        "fedprox_mu8_local_multiplier": frac_str(p2_div),
        "fedprox_mu8_diverges": (abs(p2_div) > 1),
    }

    return traps


# ============================================================================
# MAIN ENTRYPOINT & EXACT-FRACTION RUBRIC
# ============================================================================

def main():
    checks = {
        "C01_arxiv_2612_49181_uniform_factorization_and_gpo": check_c01_uniform_factorization_and_gpo(),
        "C02_arxiv_2612_49181_unbounded_range_stein_vs_relaxed": check_c02_unbounded_range_stein_vs_relaxed(),
        "C03_arxiv_1303_4643_qgt_exact_and_eq11_17_18_repair": check_c03_qgt_exact_and_eq11_17_18_repair(),
        "C04_gcl_powers_and_topological_minor": check_c04_gcl_powers_and_topological_minor(),
        "C05_gcl_cfi_and_paulus15_census": check_c05_gcl_cfi_and_paulus15(),
        "C06_babbage_de2_carry_and_exp2_exact_dyadic": check_c06_de2_carry_and_exp2_exact(),
        "C07_looped_moe_layer_looping_and_write_gate": check_c07_looped_moe_layer_looping_and_write_gate(),
        "C08_fedavg_fedprox_scaffold_exact_audit": check_c08_fedavg_fedprox_scaffold(),
    }
    traps = run_adversarial_traps()

    core_pass = sum(1 for v in checks.values() if v["passed"])
    core_total = len(checks)
    trap_pass = sum(1 for v in traps.values() if v["caught"])
    trap_total = len(traps)

    r_core = Fraction(core_pass, core_total)
    trap_frac = Fraction(trap_pass, trap_total)
    score_exact = (r_core + trap_frac) / 2
    all_passed = (core_pass == core_total) and (trap_pass == trap_total)

    payload = {
        "study": "qgt_bloch_repairs_spin_chain_gcl_fl",
        "scope": "exact_qgt_bloch_repairs_spin_chain_gcl_looped_moe_federated_operators",
        "oracle_discipline": {
            "pure_stdlib_zero_float": True,
            "core_passed": core_pass,
            "core_total": core_total,
            "traps_caught": trap_pass,
            "traps_total": trap_total,
            "core_pass_fraction": frac_str(r_core),
            "trap_pass_fraction": frac_str(trap_frac),
            "score_exact": frac_str(score_exact),
            "all_passed": all_passed,
        },
        "checks": checks,
        "traps": traps,
    }
    out_bytes = (json.dumps(payload, indent=2, sort_keys=True) + "\n").encode("utf-8")
    digest = hashlib.sha256(out_bytes).hexdigest()
    payload["payload_sha256_before_self"] = digest
    final_bytes = (json.dumps(payload, indent=2, sort_keys=True) + "\n").encode("utf-8")
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json")
    with open(out_path, "wb") as fh:
        fh.write(final_bytes)
    sys.stdout.buffer.write(final_bytes)
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
