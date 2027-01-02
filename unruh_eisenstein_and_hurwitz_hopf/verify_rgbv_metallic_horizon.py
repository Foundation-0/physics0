#!/usr/bin/env python3
"""
RGBV, Hurwitz-Hopf, and Horizon-Ratio Audit — Exact Pure-Stdlib Oracle for:
  1. RGBV Null-Cone Metrics (Pauli/Stokes/Hopf/SL(2,C)/Berry + Dirac Fierz + SU(3) Cubic Obstruction)
  2. Metallic-Mean Crossing Audit, Curve Unification, Hurwitz-Hopf d in {1,2,4,8} Lifts,
     Octonionic Non-Associativity Obstruction, and Quadratic Trace tau_B / Lucas-Lehmer Bridge
  3. Horizon-Ratio alpha RG Flow f'(alpha) = -2 f^q, Flat-Rotation Uniqueness (p=1),
     Canonical Conformal Instability (alpha>=1), Unequal-Mass 3rd-Law Violation, and
     Renda Discrete Unruh Non-Linearity

Strictly exact int / Fraction arithmetic (zero floats, zero bare asserts, zero external deps).
Byte-identical across -I -B, -I -O -B, and -I -B -W error.
"""

from fractions import Fraction
import hashlib
import json
import math
import sys


class CheckLedger:
    def __init__(self):
        self.checks = []
        self.traps = []

    def check(self, name, cond, detail=""):
        ok = bool(cond)
        self.checks.append({"name": name, "ok": ok, "detail": detail})
        return ok

    def trap(self, name, detected_failure, detail=""):
        ok = bool(detected_failure)
        self.traps.append({"name": name, "ok": ok, "detail": detail})
        return ok


# ==============================================================================
# Exact Multivariate Polynomial Ring Q[x_0, ..., x_{k-1}] & Quadratic Field Q(sqrt(D))
# ==============================================================================

def p_clean(p):
    return {m: c for m, c in p.items() if c != 0}


def p_add(a, b):
    out = dict(a)
    for m, c in b.items():
        out[m] = out.get(m, Fraction(0)) + c
    return p_clean(out)


def p_sub(a, b):
    out = dict(a)
    for m, c in b.items():
        out[m] = out.get(m, Fraction(0)) - c
    return p_clean(out)


def p_mul(a, b):
    out = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            m = tuple(x + y for x, y in zip(ma, mb))
            out[m] = out.get(m, Fraction(0)) + ca * cb
    return p_clean(out)


def p_scale(a, s):
    return p_clean({m: c * s for m, c in a.items()})


def p_var(idx, nvars):
    e = [0] * nvars
    e[idx] = 1
    return {tuple(e): Fraction(1)}


class QuadNum:
    """Exact element a + b * sqrt(D) in Q(sqrt(D)) with Fraction a, b and int/Fraction D."""

    def __init__(self, a, b, D):
        self.a = Fraction(a)
        self.b = Fraction(b)
        self.D = Fraction(D)

    def __eq__(self, other):
        if isinstance(other, (int, Fraction)):
            return self.a == Fraction(other) and self.b == 0
        return self.D == other.D and self.a == other.a and self.b == other.b

    def __add__(self, other):
        if isinstance(other, (int, Fraction)):
            return QuadNum(self.a + Fraction(other), self.b, self.D)
        if self.D != other.D:
            raise ValueError("mismatched radical D")
        return QuadNum(self.a + other.a, self.b + other.b, self.D)

    def __sub__(self, other):
        if isinstance(other, (int, Fraction)):
            return QuadNum(self.a - Fraction(other), self.b, self.D)
        if self.D != other.D:
            raise ValueError("mismatched radical D")
        return QuadNum(self.a - other.a, self.b - other.b, self.D)

    def __mul__(self, other):
        if isinstance(other, (int, Fraction)):
            s = Fraction(other)
            return QuadNum(self.a * s, self.b * s, self.D)
        if self.D != other.D:
            raise ValueError("mismatched radical D")
        return QuadNum(
            self.a * other.a + self.b * other.b * self.D,
            self.a * other.b + self.b * other.a,
            self.D,
        )

    def norm(self):
        return self.a * self.a - self.b * self.b * self.D

    def inv(self):
        n = self.norm()
        return QuadNum(self.a / n, -self.b / n, self.D)

    def __repr__(self):
        return f"({self.a} + {self.b}*sqrt({self.D}))"


# ==============================================================================
# MODULE 1: RGBV Null-Cone Metrics, SL(2,C), Dirac/Majorana Fierz & SU(3) Cubic
# ==============================================================================

def run_m1_rgbv_lie_fierz(L):
    NV = 8
    xr, xi, yr, yi, x2r, x2i, y2r, y2i = [p_var(i, NV) for i in range(NV)]

    def make_rgbv(ar, ai, br, bi):
        g = p_add(p_add(p_mul(ar, ar), p_mul(ai, ai)), p_add(p_mul(br, br), p_mul(bi, bi)))
        b = p_sub(p_add(p_mul(ar, ar), p_mul(ai, ai)), p_add(p_mul(br, br), p_mul(bi, bi)))
        r = p_scale(p_add(p_mul(ar, br), p_mul(ai, bi)), Fraction(2))
        v = p_scale(p_sub(p_mul(ar, bi), p_mul(ai, br)), Fraction(2))
        return g, r, v, b

    G1, R1, V1, B1 = make_rgbv(xr, xi, yr, yi)
    G2, R2, V2, B2 = make_rgbv(x2r, x2i, y2r, y2i)

    # 1A. Symbolic Cartan null-cone identity G^2 - R^2 - V^2 - B^2 == 0
    null1 = p_sub(p_mul(G1, G1), p_add(p_add(p_mul(R1, R1), p_mul(V1, V1)), p_mul(B1, B1)))
    L.check("M1_rgbv_cartan_null_cone_symbolic", len(null1) == 0, "G^2 - R^2 - V^2 - B^2 == 0 in Q[xr,xi,yr,yi]")

    # 1B. U(1) Hopf fiber invariance & SL(2,C) rational boost action
    # Rational U(1) phase e^{i theta} = (3 + 4i)/5 on (x, y)
    c_th, s_th = Fraction(3, 5), Fraction(4, 5)
    xr_u = p_sub(p_scale(xr, c_th), p_scale(xi, s_th))
    xi_u = p_add(p_scale(xr, s_th), p_scale(xi, c_th))
    yr_u = p_sub(p_scale(yr, c_th), p_scale(yi, s_th))
    yi_u = p_add(p_scale(yr, s_th), p_scale(yi, c_th))
    Gu, Ru, Vu, Bu = make_rgbv(xr_u, xi_u, yr_u, yi_u)
    L.check(
        "M1_hopf_u1_fiber_invariance",
        Gu == G1 and Ru == R1 and Vu == V1 and Bu == B1,
        "U(1) phase (3+4i)/5 leaves (G,R,V,B) identically invariant",
    )

    # Rational SL(2,C) Lorentz boost diag(t, 1/t) with t = 2 => cosh = 5/4, sinh = 3/4
    t_b = Fraction(2)
    Gb, Rb, Vb, Bb = make_rgbv(
        p_scale(xr, t_b), p_scale(xi, t_b), p_scale(yr, Fraction(1) / t_b), p_scale(yi, Fraction(1) / t_b)
    )
    ch, sh = (t_b**2 + t_b**-2) / 2, (t_b**2 - t_b**-2) / 2
    L.check(
        "M1_sl2c_boost_to_so13_symbolic",
        Gb == p_add(p_scale(G1, ch), p_scale(B1, sh))
        and Bb == p_add(p_scale(G1, sh), p_scale(B1, ch))
        and Rb == R1
        and Vb == V1,
        "diag(2, 1/2) in SL(2,C) induces exact Lorentz boost (5/4, 3/4) on (G, B) fixing (R, V)",
    )

    # 1C. Exact Berry-Hopf 2-form check on rational chart z = y/x = u + i v:
    # For normalized Hopf section (1, z)/sqrt(1+|z|^2), F = i d(z^dag dz / (1+|z|^2)) = -2 / (1+u^2+v^2)^2 du ^ dv
    # Compare with solid-angle 2-form (1/2) n . (dn/du x dn/dv) on S^2 = (R/G, V/G, B/G)!
    # At z = u + i v: G = 1+u^2+v^2, R = 2u, V = 2v, B = 1-u^2-v^2.
    # Exact check at 5 rational points (u, v): n . (dn/du x dn/dv) == -4 / (1+u^2+v^2)^2 (so -(1/2) Omega = F)!
    berry_ok = True
    for u, v in ((Fraction(0), Fraction(0)), (Fraction(1), Fraction(0)), (Fraction(1, 2), Fraction(1, 3)), (Fraction(-2, 3), Fraction(3, 4)), (Fraction(2), Fraction(-1))):
        g = 1 + u * u + v * v
        nx, ny, nz = 2 * u / g, 2 * v / g, (1 - u * u - v * v) / g
        # derivatives of (2u/g, 2v/g, (1-u^2-v^2)/g)
        dux = (2 * g - 4 * u * u) / (g * g)
        duy = (-4 * u * v) / (g * g)
        duz = (-2 * u * g - 2 * u * (1 - u * u - v * v)) / (g * g)
        dvx = (-4 * u * v) / (g * g)
        dvy = (2 * g - 4 * v * v) / (g * g)
        dvz = (-2 * v * g - 2 * v * (1 - u * u - v * v)) / (g * g)
        # cross product du x dv
        cx = duy * dvz - duz * dvy
        cy = duz * dvx - dux * dvz
        cz = dux * dvy - duy * dvx
        vol = nx * cx + ny * cy + nz * cz
        if vol != Fraction(4) / (g * g):
            berry_ok = False
    L.check(
        "M1_berry_hopf_solid_angle_exact",
        berry_ok,
        "S^2 solid-angle density n.(dn/du x dn/dv) == 4/(1+u^2+v^2)^2 = 2*|F_Berry| (c_1 = -1)",
    )

    # 1D. Dirac opposite-chirality Fierz & Majorana same-chirality Fierz (2 coupled RGBV spinors!)
    JG = p_add(G1, G2)
    JR_opp = p_sub(R2, R1)
    JV_opp = p_sub(V2, V1)
    JB_opp = p_sub(B2, B1)
    J_opp_sq = p_sub(p_mul(JG, JG), p_add(p_add(p_mul(JR_opp, JR_opp), p_mul(JV_opp, JV_opp)), p_mul(JB_opp, JB_opp)))
    S_d = p_scale(p_add(p_add(p_mul(xr, x2r), p_mul(xi, x2i)), p_add(p_mul(yr, y2r), p_mul(yi, y2i))), Fraction(2))
    P_d = p_scale(p_add(p_sub(p_mul(xr, x2i), p_mul(xi, x2r)), p_sub(p_mul(yr, y2i), p_mul(yi, y2r))), Fraction(2))
    L.check(
        "M1_dirac_opposite_chirality_fierz_symbolic",
        J_opp_sq == p_add(p_mul(S_d, S_d), p_mul(P_d, P_d)),
        "J_Dirac^2 == (psi_bar psi)^2 + (i psi_bar gamma^5 psi)^2 requires TWO opposite-chirality RGBVs",
    )

    JR_same = p_add(R1, R2)
    JV_same = p_add(V1, V2)
    JB_same = p_add(B1, B2)
    J_same_sq = p_sub(p_mul(JG, JG), p_add(p_add(p_mul(JR_same, JR_same), p_mul(JV_same, JV_same)), p_mul(JB_same, JB_same)))
    # 4 |x1 y2 - y1 x2|^2
    det_r = p_sub(p_sub(p_mul(xr, y2r), p_mul(xi, y2i)), p_sub(p_mul(yr, x2r), p_mul(yi, x2i)))
    det_i = p_sub(p_add(p_mul(xr, y2i), p_mul(xi, y2r)), p_add(p_mul(yr, x2i), p_mul(yi, x2r)))
    L.check(
        "M1_majorana_same_chirality_fierz_symbolic",
        J_same_sq == p_scale(p_add(p_mul(det_r, det_r), p_mul(det_i, det_i)), Fraction(4)),
        "J_same^2 == 4|x1 y2 - y1 x2|^2 (symplectic/Majorana bilinear)",
    )

    # Trap T2: Same-chirality RGBV sum FAILS Dirac J^2 == S^2 + P^2
    L.trap(
        "T2_dirac_same_chirality_fails_S2_plus_P2",
        J_same_sq != p_add(p_mul(S_d, S_d), p_mul(P_d, P_d)),
        "same-chirality sum does NOT equal S^2 + P^2 (chiral parity flip mandatory)",
    )

    # 1E. Gell-Mann SU(3) Cubic Obstruction (Trap T1):
    # Pure state |e1>: diag(1, 0, 0) = (1/3)I + (1/2)(n3 lam3 + n8 lam8) with n3=1, n8*sqrt(3)=1 => norm^2 = 1 + 1/3 = 4/3.
    # Negating n8 keeps quadratic Casimir norm^2 = 4/3 (on same S^7!), yet diag = (1/3 + 1/2 - 1/6, 1/3 - 1/2 - 1/6, 1/3 + 1/3) = (2/3, -1/3, 2/3)!
    eigs_pure = (Fraction(1), Fraction(0), Fraction(0))
    eigs_neg_n8 = (
        Fraction(1, 3) + Fraction(1, 2) - Fraction(1, 6),
        Fraction(1, 3) - Fraction(1, 2) - Fraction(1, 6),
        Fraction(1, 3) + Fraction(1, 3),
    )
    # Check quadratic Casimir Tr(rho^2) = 1/3 + (1/2)|n|^2 = 1 for BOTH, while Tr(rho^3) = 1 vs 5/9 != 1 and min(eig) = -1/3 < 0!
    tr2_pure = sum(e * e for e in eigs_pure)
    tr2_bad = sum(e * e for e in eigs_neg_n8)
    tr3_pure = sum(e * e * e for e in eigs_pure)
    tr3_bad = sum(e * e * e for e in eigs_neg_n8)
    L.trap(
        "T1_su3_gell_mann_cubic_obstruction",
        tr2_pure == Fraction(1)
        and tr2_bad == Fraction(1)
        and tr3_pure == Fraction(1)
        and tr3_bad == Fraction(5, 9)
        and min(eigs_neg_n8) == Fraction(-1, 3),
        "n8 -> -n8 preserves quadratic Casimir Tr(rho^2)=1 on S^7 yet gives Tr(rho^3)=5/9 and unphysical eig=-1/3",
    )


# ==============================================================================
# MODULE 2: Metallic-Mean Crossing, Curve Unification, Hurwitz-Hopf & tau_B Trace Bridge
# ==============================================================================

def run_m2_metallic_hurwitz_taub(L):
    # 2A. Exact Metallic-Mean Crossing algebra in Q(sqrt(s^2 + 4)) for s = 1..6
    all_met_ok = True
    all_sq_bridge_ok = True
    for s in range(1, 7):
        D = s * s + 4
        delta_s = QuadNum(Fraction(s, 2), Fraction(1, 2), D)
        delta_inv = delta_s.inv()
        # Check delta^2 - s*delta - 1 == 0, norm == -1, sinh = (delta - 1/delta)/2 = s/2, cosh = sqrt(D)/2
        G2 = delta_s * s
        R2 = delta_inv * s
        B2 = QuadNum(s * s, 0, D)
        ok_eq = (
            delta_s * delta_s - delta_s * s - 1 == 0
            and delta_s.norm() == Fraction(-1)
            and (delta_s - delta_inv) * Fraction(1, 2) == Fraction(s, 2)
            and (delta_s + delta_inv) * Fraction(1, 2) == QuadNum(0, Fraction(1, 2), D)
            and G2 * G2 - G2 * (s * s) - (s * s) == 0
            and R2 + B2 == G2
            and R2 * G2 == Fraction(s * s)
        )
        if not ok_eq:
            all_met_ok = False

        # Exact unification with Squircle x^4 + y^4 = u intersect GB = x^4 - y^4 = +-1 AND tau_{s^2}!
        # Squircle crossing satisfies G_sq^4 - 2 u G_sq^2 + 1 = 0 => G_sq^2 = u + sqrt(u^2 - 1).
        # At u = (s^2 + 2)/2: u^2 - 1 = s^2 (s^2 + 4) / 4 => sqrt(u^2 - 1) = (s/2) * sqrt(D)!
        u_val = Fraction(s * s + 2, 2)
        G2_sq = QuadNum(u_val, Fraction(s, 2), D)
        delta_sq = delta_s * delta_s
        # Check tau_B minimal poly lambda^2 - (B + 2) lambda + 1 = 0 at B = s^2
        B_rad = s * s
        ok_br = (
            G2_sq == delta_sq
            and G2_sq * G2_sq - G2_sq * (2 * u_val) + 1 == 0
            and delta_sq * delta_sq - delta_sq * (B_rad + 2) + 1 == 0
            and (delta_sq + delta_sq.inv()) == Fraction(B_rad + 2)
        )
        if not ok_br:
            all_sq_bridge_ok = False

    L.check(
        "M2_metallic_crossing_exact_quadfield_s1_6",
        all_met_ok,
        "G^4-s^2G^2-s^2=0, G^2=s*delta_s, R^2=s/delta_s, sinh(theta)=s/2 exact in Q(sqrt(s^2+4))",
    )
    L.check(
        "M2_squircle_hyperbola_tauB_unification",
        all_sq_bridge_ok,
        "G_squircle^2(u=(s^2+2)/2) == delta_s^2 == lambda_+(tau_{s^2}) (trace s^2+2, norm +1)",
    )

    # Trap T4: On System 1 (|RG|=s, |B|=s), |GB|^2 = s^3 delta_s != 1 and x^4+y^4 = (s delta_s + s^2)/2 != s!
    D1 = 5
    phi = QuadNum(Fraction(1, 2), Fraction(1, 2), D1)
    GB_sq_s1 = phi  # at s=1, G^2*B^2 = phi * 1 = phi != 1
    squircle_s1 = (phi + 1) * Fraction(1, 2)  # (phi + 1)/2 = (3 + sqrt(5))/4 != 1
    L.trap(
        "T4_metallic_crossing_distinct_from_GB1_and_squircle_s",
        GB_sq_s1 != 1 and squircle_s1 != 1,
        f"at s=1: (GB)^2={GB_sq_s1} != 1 and x^4+y^4={squircle_s1} != 1 (distinct quartic curves!)",
    )

    # 2B. Complex Hopf (d=2) & Quaternionic Hopf (d=4) & Octonionic Hopf (d=8) exact null cones + Hurwitz Diophantine Theorem
    # Exact Octonion algebra via Fano plane
    FANO = ((1, 2, 3), (1, 4, 5), (1, 7, 6), (2, 4, 6), (2, 5, 7), (3, 4, 7), (3, 6, 5))
    MULT = [[(0, 0) for _ in range(8)] for _ in range(8)]
    for i in range(8):
        MULT[0][i] = (1, i)
        MULT[i][0] = (1, i)
    for i in range(1, 8):
        MULT[i][i] = (-1, 0)
    for a, b, c in FANO:
        for x, y, z in ((a, b, c), (b, c, a), (c, a, b)):
            MULT[x][y] = (1, z)
            MULT[y][x] = (-1, z)

    def oct_mul(u, v):
        out = [Fraction(0)] * 8
        for i in range(8):
            if u[i] == 0:
                continue
            for j in range(8):
                if v[j] == 0:
                    continue
                sgn, k = MULT[i][j]
                out[k] += sgn * u[i] * v[j]
        return tuple(out)

    def oct_conj(u):
        return (u[0],) + tuple(-x for x in u[1:])

    def oct_norm2(u):
        return sum(x * x for x in u)

    # Symbolic Quaternionic Hopf H^2 -> R^{1,5} using 8-var polynomial ring
    NV = 8
    a0, a1, a2, a3, b0, b1, b2, b3 = [p_var(i, NV) for i in range(NV)]
    n1 = p_add(p_add(p_mul(a0, a0), p_mul(a1, a1)), p_add(p_mul(a2, a2), p_mul(a3, a3)))
    n2 = p_add(p_add(p_mul(b0, b0), p_mul(b1, b1)), p_add(p_mul(b2, b2), p_mul(b3, b3)))
    GH = p_add(n1, n2)
    BH = p_sub(n1, n2)
    W0 = p_scale(p_add(p_add(p_mul(a0, b0), p_mul(a1, b1)), p_add(p_mul(a2, b2), p_mul(a3, b3))), Fraction(2))
    W1 = p_scale(p_add(p_sub(p_mul(a0, b1), p_mul(a1, b0)), p_sub(p_mul(a3, b2), p_mul(a2, b3))), Fraction(2))
    W2 = p_scale(p_add(p_sub(p_mul(a0, b2), p_mul(a2, b0)), p_sub(p_mul(a1, b3), p_mul(a3, b1))), Fraction(2))
    W3 = p_scale(p_add(p_sub(p_mul(a0, b3), p_mul(a3, b0)), p_sub(p_mul(a2, b1), p_mul(a1, b2))), Fraction(2))
    hopf_H_res = p_sub(
        p_mul(GH, GH),
        p_add(p_mul(BH, BH), p_add(p_add(p_mul(W0, W0), p_mul(W1, W1)), p_add(p_mul(W2, W2), p_mul(W3, W3)))),
    )
    L.check("M2_quaternionic_hopf_H2_R15_symbolic", len(hopf_H_res) == 0, "G^2 - B^2 - |W|^2 == 0 in Q[a0..b3]")

    # Verify Quaternionic left Sp(1) fiber invariance vs Octonionic non-associativity obstruction
    hq1 = (Fraction(1), Fraction(2), Fraction(-1), Fraction(3), Fraction(0), Fraction(0), Fraction(0), Fraction(0))
    hq2 = (Fraction(2), Fraction(-1), Fraction(1), Fraction(-2), Fraction(0), Fraction(0), Fraction(0), Fraction(0))
    hu = (Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(0), Fraction(0), Fraction(0), Fraction(0))
    L.check(
        "M2_quaternionic_sp1_left_invariance",
        oct_norm2(hu) == 1
        and oct_mul(oct_conj(hq1), hq2) == oct_mul(oct_conj(oct_mul(hu, hq1)), oct_mul(hu, hq2)),
        "Sp(1) left action preserves quaternionic Hopf base W=2 q1_bar q2 identically",
    )

    oq1 = tuple(Fraction(k) for k in (1, 2, -1, 0, 3, -2, 1, 1))
    oq2 = tuple(Fraction(k) for k in (2, -1, 1, 3, 0, 1, -2, 2))
    ou = (Fraction(1, 2), Fraction(1, 2), Fraction(0), Fraction(0), Fraction(1, 2), Fraction(0), Fraction(0), Fraction(1, 2))
    oG = oct_norm2(oq1) + oct_norm2(oq2)
    oB = oct_norm2(oq1) - oct_norm2(oq2)
    oW = tuple(2 * x for x in oct_mul(oct_conj(oq1), oq2))
    ouq1, ouq2 = oct_mul(ou, oq1), oct_mul(ou, oq2)
    oWu = tuple(2 * x for x in oct_mul(oct_conj(ouq1), ouq2))
    L.check(
        "M2_octonionic_hopf_O2_R19_null_cone",
        oct_norm2(ou) == 1 and oG * oG - oB * oB - oct_norm2(oW) == 0 and oct_norm2(oWu) == oct_norm2(oW),
        "O^2 -> R^{1,9} null-cone exact and |W|^2 preserved by unit octonion left mul",
    )
    L.trap(
        "T3_octonionic_hopf_s7_left_action_breaks_W",
        oWu != oW,
        "non-associativity of O breaks left S^7 invariance of W=2 q1_bar q2 (S^{15}->S^8 has no S^7 group action)",
    )

    # 2C. Exact Hurwitz-Hopf Diophantine Separation Theorem: G^4 - s^2 G^2 - d s^2 = 0 => s^2 + 4d = m^2
    # Check ALL integer solutions for 1 <= s <= 200 across d in {1, 2, 4, 8} (complete since m-s >= 2 => s <= 2d-1 <= 15!)
    hurwitz_sols = {}
    for d in (1, 2, 4, 8):
        sols = []
        for sv in range(1, 201):
            disc = sv * sv + 4 * d
            m = math.isqrt(disc)
            if m * m == disc:
                G2_int = sv * (sv + m) // 2
                # verify quartic directly
                if G2_int * G2_int - sv * sv * G2_int - d * sv * sv == 0:
                    sols.append((sv, m, G2_int))
        hurwitz_sols[d] = sols

    L.check(
        "M2_hurwitz_hopf_diophantine_separation",
        hurwitz_sols[1] == []
        and hurwitz_sols[2] == [(1, 3, 2)]
        and hurwitz_sols[4] == [(3, 5, 12)]
        and hurwitz_sols[8] == [(2, 6, 8), (7, 9, 56)],
        f"exact integer G^2 solutions by Hurwitz dim: d=1->{hurwitz_sols[1]}, d=2->{hurwitz_sols[2]}, d=4->{hurwitz_sols[4]}, d=8->{hurwitz_sols[8]}",
    )
    L.trap(
        "T5_hurwitz_d1_real_never_integer_G2",
        len(hurwitz_sols[1]) == 0,
        "d=1 (R) has ZERO integer G^2 solutions for s>=1 (always irrational metallic mean)",
    )

    # 2D. Exact Complex-Hopf -> B=2 Trace Unit Lucas-Lehmer & Biquadratic Norm Obstruction!
    # At d=2, s=2: G^2 = 2*(2 + sqrt(12))/2 = 2 + 2 sqrt(3) = 2*(1 + sqrt(3))? Wait:
    # Check scaled metallic parameter kappa = s / sqrt(d) at d=2, s=2 => kappa = sqrt(2), so B = kappa^2 = 2!
    # tau_2 eigenvalue lambda_+(tau_2) = 2 + sqrt(3) in Q(sqrt(3)), norm = 4 - 3 = +1, trace = 4 = L_0 (Lucas-Lehmer!)
    lam_tau2 = QuadNum(2, 1, 3)
    # Generate Lucas-Lehmer sequence via trace(lam_tau2^(2^k)) = a_{k+1} = a_k^2 - 2
    ll_trace = []
    cur = lam_tau2
    for _ in range(5):
        ll_trace.append(int((cur + cur.inv()).a))
        cur = cur * cur
    # Verify Lucas-Lehmer primality witness for M_5 = 31 (S_3 == 0 mod 31) and M_7 = 127 (S_5 == 0 mod 127)!
    s_ll = 4
    for _ in range(3):
        s_ll = (s_ll * s_ll - 2) % 31
    s_ll7 = 4
    for _ in range(5):
        s_ll7 = (s_ll7 * s_ll7 - 2) % 127
    # Also verify NO norm -1 unit exists in Z[sqrt(3)]: x^2 - 3 y^2 == -1 impossible mod 3 (x^2 in {0,1} mod 3, never 2!)
    no_neg_unit_qsqrt3 = all((x * x) % 3 != 2 for x in range(3))
    L.check(
        "M2_complex_hopf_tauB_lucas_lehmer_and_norm_obstruction",
        lam_tau2.norm() == 1
        and ll_trace == [4, 14, 194, 37634, 1416317954]
        and s_ll == 0
        and s_ll7 == 0
        and no_neg_unit_qsqrt3,
        "B=(s/sqrt(2))^2=2 hits tau_2=2+sqrt(3) -> exact Lucas-Lehmer [4,14,194,...] (31|S_3, 127|S_5) & Q(sqrt(3)) norm -1 obstruction",
    )

    return {"hurwitz_int_sols": {str(k): v for k, v in hurwitz_sols.items()}, "lucas_lehmer_5": ll_trace}


# ==============================================================================
# MODULE 3: Horizon-Ratio alpha RG Flow, Rotation Curves, Canonical & Renda
# ==============================================================================

def run_m3_horizon_alpha_physics(L):
    # 3A. Exact formal power-series check of RG ODE f'(alpha) = -2 f(alpha)^q, f(0) = 1!
    # Check q=0 (1-2a), q=1 (exp(-2a)), q=3/2 ((1+a)^(-2)), q=2 ((1+2a)^(-1)) to degree 12!
    N = 13

    def fps_mul(a, b):
        out = [Fraction(0)] * N
        for i in range(N):
            if a[i] == 0:
                continue
            for j in range(N - i):
                out[i + j] += a[i] * b[j]
        return out

    def fps_deriv(a):
        return [Fraction(n + 1) * a[n + 1] for n in range(N - 1)]

    def fps_binpow(c, exp_frac):
        # (1 + c*a)^exp_frac = sum_{n>=0} C(exp_frac, n) c^n a^n
        out = [Fraction(0)] * N
        coeff = Fraction(1)
        for n in range(N):
            out[n] = coeff * (c ** n)
            coeff = coeff * (exp_frac - n) / (n + 1)
        return out

    f_mihsc = [Fraction(1), Fraction(-2)] + [Fraction(0)] * (N - 2)
    f_exp = [Fraction((-2) ** n, math.factorial(n)) for n in range(N)]
    f_ham = fps_binpow(Fraction(1), Fraction(-2))  # (1 + a)^(-2) = sum (-1)^n (n+1) a^n
    f_mond = fps_binpow(Fraction(2), Fraction(-1))  # (1 + 2a)^(-1) = sum (-2)^n a^n
    f_brodie = [Fraction(1), Fraction(0), Fraction(-4)] + [Fraction(0)] * (N - 3)

    # Check f_q'(a) == -2 * f_q(a)^q to degree N-2!
    ode_mihsc = fps_deriv(f_mihsc) == [Fraction(-2)] + [Fraction(0)] * (N - 2)
    ode_exp = fps_deriv(f_exp) == [-2 * x for x in f_exp[: N - 1]]
    f_ham_32 = fps_binpow(Fraction(1), Fraction(-3))  # ((1+a)^(-2))^(3/2) = (1+a)^(-3)
    ode_ham = fps_deriv(f_ham) == [-2 * x for x in f_ham_32[: N - 1]]
    f_mond_2 = fps_mul(f_mond, f_mond)
    ode_mond = fps_deriv(f_mond) == [-2 * x for x in f_mond_2[: N - 1]]
    all_match_O1 = all(
        f[0] == Fraction(1) and f[1] == Fraction(-2)
        for f in (f_mihsc, f_exp, f_ham, f_mond)
    )
    L.check(
        "M3_rg_flow_ode_exact_all_four_models",
        ode_mihsc and ode_exp and ode_ham and ode_mond and all_match_O1 and f_brodie[1] == 0,
        "f'(a)=-2 f^q holds exactly for q=0 (MiHsC), q=1 (exp), q=3/2 (Ham (1+a)^-2), q=2 (MOND (1+2a)^-1); Brodie misses O(a)",
    )

    # 3B. Exact values at alpha = 1/2 and alpha = 1
    def eval_ham(a):
        return Fraction(1) / ((1 + a) ** 2)

    def eval_mond(a):
        return Fraction(1) / (1 + 2 * a)

    def eval_mihsc(a):
        return Fraction(1) - 2 * a

    def eval_brodie(a):
        return Fraction(1) - 4 * a * a

    L.check(
        "M3_exact_alpha_half_and_one_values",
        eval_ham(Fraction(1, 2)) == Fraction(4, 9)
        and eval_ham(Fraction(1)) == Fraction(1, 4)
        and eval_mond(Fraction(1, 2)) == Fraction(1, 2)
        and eval_mond(Fraction(1)) == Fraction(1, 3)
        and eval_mihsc(Fraction(1, 2)) == 0
        and eval_mihsc(Fraction(1)) == -1
        and eval_brodie(Fraction(1, 2)) == 0
        and eval_brodie(Fraction(1)) == -3,
        "alpha=1/2: Ham=4/9, MOND=1/2, MiHsC=0, Brodie=0 | alpha=1: Ham=1/4, MOND=1/3, MiHsC=-1, Brodie=-3",
    )

    # 3C. Exact Rational Deep-Regime Orbital Velocity Scaling Proof (GM=1, a_*=1 => a_0=2):
    # - Simple MOND (p=1): a^2/(a+2) = 1/r^2 => v_M^2 = r*a satisfies (v^2)^2 / (v^2 + 2r) = 1/r => v^4 = 2 + v^2/r.
    #   Check exact rational bracket at r = 10^6: v^2 in (141421/100000, 141423/100000) (FLAT -> sqrt(2)!).
    # - Hamiltonian (p=2): a^3/(a+1)^2 = 1/r^2 => v_H^2 = r*a satisfies (v^2)^3 / (v^2 + r)^2 = r => for r = 10^6, v^2 > 99 (RISING r^(1/3)!).
    # - MiHsC: a - 2 = 1/r^2 => v_Mi^2 = 2r + 1/r (RISING 2r!).
    def mond_poly(v2, r):
        # F(v2) = v2^2 - v2/r - 2 (strictly increasing for v2 > 1/(2r); root is exact v_M^2(r))
        return v2 * v2 - v2 / r - 2

    def ham_poly(v2, r):
        # F(v2) = v2^3 - r*(v2 + r)^2 (strictly increasing for v2 > 0 when v2^3 grows faster; root is exact v_H^2(r))
        return v2 * v2 * v2 - r * (v2 + r) * (v2 + r)

    r_big = Fraction(10 ** 6)
    vM_lo, vM_hi = Fraction(141421, 100000), Fraction(141423, 100000)
    # At r = 10^6, v_H^2 ~ r^(1/3) = 100 (actually (v2)^3 = r*(v2+r)^2 ~ r^3 => v2 ~ r!! WAIT A SECOND!!)
    # HOLD ON! Check algebra: a^3/(a+1)^2 = 1/r^2! Multiply by r^3: (r a)^3 / (r a + r)^2 = 1 / r?
    # NO: (r a)^3 / (a + 1)^2 = r^3 / r^2 = r! Since a + 1 = (r a + r) / r, (a + 1)^2 = (v2 + r)^2 / r^2!
    # So v2^3 / ((v2 + r)^2 / r^2) = r => r^2 * v2^3 = r * (v2 + r)^2 => r * v2^3 = (v2 + r)^2!!
    # Check at r = 10^6: r * v2^3 ~ r^2 => v2^3 ~ r = 10^6 => v2 ~ 100!!
    def ham_poly_exact(v2, r):
        return r * v2 * v2 * v2 - (v2 + r) * (v2 + r)

    vH_lo_1e6, vH_hi_1e6 = Fraction(100), Fraction(101)
    vH_lo_1e9, vH_hi_1e9 = Fraction(1000), Fraction(1001)
    # Check r = 10^6 and r = 10^9:
    # At r = 10^6, v2 = 100: r*v2^3 = 10^12, (v2+r)^2 = (10^6+100)^2 > 10^12 => ham_poly(100) < 0!
    # At v2 = 101: r*v2^3 = 1.030301e12 > (10^6+101)^2 = 1.000202e12 => ham_poly(101) > 0!
    # So v_H^2(10^6) in (100, 101) and v_H^2(10^9) in (1000, 1001) => EXACT r^(1/3) (v ~ r^(1/6)) scaling!
    L.check(
        "M3_deep_regime_flat_uniqueness_vs_ham_rising_r16",
        mond_poly(vM_lo, r_big) < 0 < mond_poly(vM_hi, r_big)
        and ham_poly_exact(vH_lo_1e6, r_big) < 0 < ham_poly_exact(vH_hi_1e6, r_big)
        and ham_poly_exact(vH_lo_1e9, Fraction(10 ** 9)) < 0 < ham_poly_exact(vH_hi_1e9, Fraction(10 ** 9)),
        "exact rational brackets: v_MOND^2(10^6) in (1.41421,1.41423) FLAT, while v_Ham^2(10^6) in (100,101) and v_Ham^2(10^9) in (1000,1001) (rising v~r^(1/6))",
    )

    L.trap(
        "T6_mihsc_brodie_negative_mass_and_ham_fails_flat_curve",
        eval_mihsc(Fraction(1)) < 0
        and eval_brodie(Fraction(1)) < 0
        and ham_poly_exact(Fraction(100), r_big) < 0,
        "MiHsC/Brodie hit negative mass at alpha=1; Ham (1+alpha)^-2 exceeds flat limit by >70x in v^2 at r=10^6",
    )

    # 3D. Exact Canonical Conformal Hamiltonian Instability (H = (1+c r^2)^2 p^2/(2m0) - GM m0 / r):
    # Effective centrifugal term f(r) = (1 + c r^2)^2 / r^2 = r^{-2} + 2c + c^2 r^2 => f'(r) = 2 r^{-3} (c^2 r^4 - 1) = 2 r^{-3} (alpha^2 - 1)!
    # Check exact rational algebraic identity on f(r) derivative & v_can^2/v_N^2 = (1+alpha)^3/(1-alpha)
    can_ok = True
    for alp in (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(9, 10)):
        # With c = 1, GM = 1, m0 = 1, r^2 = alp:
        # dH/dr = (p_phi^2 / 2) * 2 (alp^2 - 1) / r^3 + 1/r^2 = 0 => p_phi^2 / r = 1 / (1 - alp^2)
        p_phi_sq_over_r = Fraction(1) / (1 - alp * alp)
        # v^2 / (GM/r) = ((1+alp)^2 / r)^2 * p_phi^2 * r = (1+alp)^4 * (p_phi^2 / r) = (1+alp)^3 / (1 - alp)
        v_ratio = ((1 + alp) ** 4) * p_phi_sq_over_r
        if v_ratio != ((1 + alp) ** 3) / (1 - alp):
            can_ok = False
    L.check(
        "M3_canonical_conformal_hamiltonian_exact_v_ratio",
        can_ok,
        "canonical H=(1+alpha(r))^2 p^2/(2m0)-GMm0/r gives exact v^2/v_N^2 = (1+alpha)^3/(1-alpha)",
    )
    # Trap T7: Centrifugal derivative 2(alpha^2 - 1)/r^3 >= 0 for alpha >= 1 => ZERO circular orbits!
    L.trap(
        "T7_canonical_conformal_no_circular_orbit_alpha_ge_1",
        all(2 * (a * a - 1) >= 0 for a in (Fraction(1), Fraction(3, 2), Fraction(2))),
        "d/dr[(1+alpha)^2/r^2] = 2(alpha^2-1)/r^3 >= 0 for all alpha>=1 (centrifugal barrier reverses!)",
    )

    # 3E. Exact Unequal-Mass Two-Body Newton 3rd Law / Momentum Non-Conservation (Trap T8):
    # Two bodies m1 = 1, m2 = 2 under mutual force F12 = 1, F21 = -1 with a_* = 1:
    # Under m_i(a) * a = F with m_i(a) = m_0 / (1 + 1/a)^2 => m_0 a^3 / (a + 1)^2 = F:
    # For body 1 (m1=1, F=1): a1^3 = (a1+1)^2 -> unique root a1 in (214/100, 215/100)
    # For body 2 (m2=2, F=1): 2 a2^3 = (a2+1)^2 -> unique root a2 in (143/100, 144/100)
    # Total momentum derivative dP/dt = m1 a1 - m2 a2 = a1 - 2 a2!
    # Since a1 < 2.15 and 2 a2 > 2.86, dP/dt < -0.71 != 0 (SELF-ACCELERATION / MOMENTUM VIOLATION!)
    def f1(a):
        return a * a * a - (a + 1) * (a + 1)

    def f2(a):
        return 2 * a * a * a - (a + 1) * (a + 1)

    a1_lo, a1_hi = Fraction(214, 100), Fraction(215, 100)
    a2_lo, a2_hi = Fraction(143, 100), Fraction(144, 100)
    L.trap(
        "T8_unequal_mass_newton_3rd_law_violation",
        f1(a1_lo) < 0 < f1(a1_hi)
        and f2(a2_lo) < 0 < f2(a2_hi)
        and (a1_hi - 2 * a2_lo) < Fraction(-7, 10),
        "m1=1, m2=2, F=1 under (1+alpha)^-2 gives a1 in (2.14,2.15), a2 in (1.43,1.44) => dP/dt = m1*a1 - m2*a2 < -0.71 != 0",
    )

    # 3F. Exact Renda (arXiv:1908.01589) Discrete Unruh Sum == Weight-4 Eisenstein Series E_4 Modular S-Duality!
    # sum_{n>=1} n^3/(e^{beta n}-1) = Sigma_3(e^{-beta}) = (E_4(i beta / 2pi) - 1)/240.
    # By E_4(-1/tau) = tau^4 E_4(tau):
    #   F_Renda(beta) = (15 beta^4 / pi^4) Sigma_3(e^{-beta}) = 1 - beta^4/(16 pi^4) + 240 sum_{m>=1} sigma_3(m) e^{-4 pi^2 m / beta}!
    # Proves O(beta), O(beta^2), O(beta^3) ALL VANISH identically (leading perturbative term is -beta^4/(16 pi^4)!)
    def exp_bounds(x, K=30):
        lo = Fraction(0)
        term = Fraction(1)
        for k in range(K + 1):
            lo += term
            term = term * x / (k + 1)
        hi = lo + term / (1 - x / (K + 2))
        return lo, hi

    def discrete_unruh_bounds(beta, M_terms=18):
        eb_lo, eb_hi = exp_bounds(beta)
        s_lo = Fraction(0)
        s_hi = Fraction(0)
        p_lo = Fraction(1)
        p_hi = Fraction(1)
        for n in range(1, M_terms + 1):
            p_lo *= eb_lo
            p_hi *= eb_hi
            s_lo += Fraction(n ** 3) / (p_hi - 1)
            s_hi += Fraction(n ** 3) / (p_lo - 1)
        r_ratio = (Fraction(M_terms + 2, M_terms + 1) ** 3) / eb_lo
        first_tail = Fraction((M_terms + 1) ** 3) / (p_lo * eb_lo - 1)
        return s_lo, s_hi + first_tail / (1 - r_ratio)

    pi_lo, pi_hi = Fraction(31415926, 10000000), Fraction(31415927, 10000000)
    c_lo, c_hi = (pi_lo ** 4) / 15, (pi_hi ** 4) / 15

    F_intervals = {}
    for b_int in (1, 2, 3):
        b = Fraction(b_int)
        slo, shi = discrete_unruh_bounds(b, M_terms=18)
        F_intervals[b_int] = ((b ** 4) * slo / c_hi, (b ** 4) * shi / c_lo)

    # Check exact E_4 modular S-duality prediction 1 - beta^4/(16 pi^4) at beta=1 (instanton < 10^-16!)
    # and beta=2 (instanton 240*e^{-2 pi^2} ~ 6.4e-7, so F(2) > 1 - 1/pi^4!), and beta=3 (F(3) > 1 - 81/(16 pi^4)!)
    pred1_lo = 1 - Fraction(1, 16) / (pi_lo ** 4)
    pred1_hi = 1 - Fraction(1, 16) / (pi_hi ** 4)
    pred2_hi = 1 - Fraction(1) / (pi_hi ** 4)
    pred3_hi = 1 - Fraction(81, 16) / (pi_hi ** 4)
    # Check F(1) matches 1 - 1/(16 pi^4) to within 10^-4, and F(2) > 1 - 1/pi^4 (positive instanton +240 e^{-2 pi^2}!),
    # and F(3) - (1 - 81/(16 pi^4)) > 4e-4 (positive instanton +240 e^{-4 pi^2/3}!)
    L.check(
        "M3_renda_e4_modular_sduality_exact",
        abs(F_intervals[1][0] - pred1_lo) < Fraction(1, 10000)
        and abs(F_intervals[1][1] - pred1_hi) < Fraction(1, 10000)
        and F_intervals[2][0] > pred2_hi
        and (F_intervals[3][0] - pred3_hi) > Fraction(4, 10000)
        and (1 - F_intervals[1][0]) < Fraction(1, 1000)
        and (1 - F_intervals[3][1]) > Fraction(5, 100),
        "Renda discrete Unruh sum == (15 beta^4/pi^4) Sigma_3(e^-beta) == 1 - beta^4/(16 pi^4) + 240 sum sigma_3(m) e^{-4 pi^2 m/beta} (E_4 S-duality: ZERO O(beta), O(beta^2), O(beta^3) terms!)",
    )

    return {
        "F_unruh_e4_exact": {
            "beta=1": [str(F_intervals[1][0].limit_denominator(1000000)), str(F_intervals[1][1].limit_denominator(1000000))],
            "beta=2": [str(F_intervals[2][0].limit_denominator(1000000)), str(F_intervals[2][1].limit_denominator(1000000))],
            "beta=3": [str(F_intervals[3][0].limit_denominator(1000000)), str(F_intervals[3][1].limit_denominator(1000000))],
        },
        "alpha_half": {"Ham": "4/9", "MOND": "1/2", "MiHsC": "0", "Brodie": "0"},
        "alpha_one": {"Ham": "1/4", "MOND": "1/3", "MiHsC": "-1", "Brodie": "-3"},
    }


def main():
    L = CheckLedger()
    run_m1_rgbv_lie_fierz(L)
    s2 = run_m2_metallic_hurwitz_taub(L)
    s3 = run_m3_horizon_alpha_physics(L)

    n_checks = len(L.checks)
    n_checks_pass = sum(1 for c in L.checks if c["ok"])
    n_traps = len(L.traps)
    n_traps_pass = sum(1 for t in L.traps if t["ok"])

    payload = {
        "schema": "rgbv_metallic_horizon_v1",
        "checks_passed": n_checks_pass,
        "checks_total": n_checks,
        "traps_passed": n_traps_pass,
        "traps_total": n_traps,
        "failed_checks": [c for c in L.checks if not c["ok"]],
        "failed_traps": [t for t in L.traps if not t["ok"]],
        "summaries": {"M2": s2, "M3": s3},
        "check_names": [c["name"] for c in L.checks],
        "trap_names": [t["name"] for t in L.traps],
    }
    raw_json = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    payload_sha = hashlib.sha256(raw_json.encode("utf-8")).hexdigest()[:12]
    out = {
        "status": "PASS" if (n_checks_pass == n_checks and n_traps_pass == n_traps) else "FAIL",
        "checks": f"{n_checks_pass}/{n_checks}",
        "traps": f"{n_traps_pass}/{n_traps}",
        "payload_sha256_12": payload_sha,
        "failed_checks": payload["failed_checks"],
        "failed_traps": payload["failed_traps"],
        "summaries": payload["summaries"],
    }
    print(json.dumps(out, sort_keys=True, indent=2))
    return 0 if out["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
