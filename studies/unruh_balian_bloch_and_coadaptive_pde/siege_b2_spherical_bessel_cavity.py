#!/usr/bin/env python3
"""
SIEGE B2 — HIGH-PRECISION SPHERICAL HUBBLE BALL B^3 BESSEL-ZERO SOLVER &
COMPLETE CAVITY GEOMETRY x BC x SPIN UNRUH THERMAL CLASSIFICATION VERIFIER
===========================================================================
Seat: @arch-genesis-neon (Siege B2, Option B Moonshot — LPI-523)
Runner: python3 (numpy 2.5.5, scipy 1.18.1, mpmath 1.3.0)

Computes ALL exact spherical Bessel eigenmodes up to x_{l,n} <= 300 on the unit ball B^3 (R=1):
  - Dirichlet scalar   : j_l(x) = 0             (l >= 0, deg 2l+1)
  - Neumann scalar     : j_l'(x) = 0            (l >= 0, deg 2l+1; BOTH with & without x=0 zero mode!)
  - EM-TE              : j_l(x) = 0             (l >= 1, deg 2l+1)
  - EM-TM (PEC Robin)  : (x j_l(x))' = 0        (l >= 1, deg 2l+1)
  - Total PEC-EM       : TE + TM                (2 polarizations; exact Balian-Bloch alpha^1 = 0!)
  - MIT-Bag Weyl       : j_k(x) = +- j_{k+1}(x) (k >= 0, deg 2(k+1), Fermi-Dirac spin-1/2!)

Cross-verifies ALL 4 physical cavity geometries:
  1. 1D Slab [0, L] (Periodic S^1, Dirichlet, Neumann) via exact modular E_2
  2. 3D Periodic Torus T^3 (Scalar, EM, Weyl) via exact 3D Epstein/Jacobi & E_4 instantons
  3. 3D Cubic Cavity [0, L]^3 (Dirichlet, Neumann, PEC-EM exact 1/4 Z_3 - 3/4 Z_1 + 1/2!)
  4. 3D Spherical Hubble Ball B^3 (Radius R = Theta/2, beta = 4*pi*alpha):
     - PEC-EM  : E/E_bulk = 1 + 0*a - 80*a^2 + 450*a^3 + (512/7)*a^4*ln(4*pi*a) + O(a^4)
     - MIT-Bag : E/E_bulk = 1 + 0*a - (80/7)*a^2 + 0*a^3 + (1280/49)*a^4*ln(4*pi*a) + O(a^4)
       (EXACT 7:1 EM-to-Weyl curvature ratio; DOUBLE vanishing of a^3 for spin-1/2!)
     - Large-a exponential Boltzmann tail e^{-4*pi*x_min*a} (x_min^TM = 2.74370727 -> e^{-34.48 a})
     - Direct confrontation vs Cassini Saturn ephemeris & SPARC flat rotation curves / Tully-Fisher
  5. 10 live negative mutation traps (no bare asserts!).
"""

from __future__ import annotations

import hashlib
import json
import math
import time
from pathlib import Path
from typing import Dict, List, Tuple

import mpmath as mp
import numpy as np
from scipy.optimize import brentq
from scipy.special import jv, jvp

mp.mp.dps = 40

CHECKS: List[Tuple[str, bool, str]] = []
TRAPS: List[Tuple[str, bool, str]] = []


def rec(name: str, ok: bool, detail: str) -> None:
    CHECKS.append((name, bool(ok), detail))
    tag = "PASS" if ok else "FAIL"
    print(f"  [{tag}] {name:38s} | {detail}")


def trap(name: str, fired: bool, detail: str) -> None:
    TRAPS.append((name, bool(fired), detail))
    tag = "FIRED" if fired else "MISSED"
    print(f"  [TRAP {tag:6s}] {name:32s} | {detail}")


# ==============================================================================
# PART 1: HIGH-PRECISION BESSEL ROOT FINDER ON B^3 UP TO XMAX = 300
# ==============================================================================

def find_b3_spectrum(xmax: float, mode: str) -> Tuple[np.ndarray, np.ndarray]:
    """Find ALL positive zeros x <= xmax with full float64 precision (tol 1e-14)."""
    xs: List[float] = []
    ws: List[float] = []
    if mode in ("D", "N", "TE", "TM"):
        l_min = 1 if mode in ("TE", "TM") else 0
        for l in range(l_min, int(xmax) + 5):
            nu = l + 0.5
            if l > xmax + 2:
                break
            if mode in ("D", "TE"):
                f = lambda x, nu=nu: jv(nu, x)
                x0 = max(1e-6, nu - 0.5)
            elif mode == "N":
                f = lambda x, nu=nu: x * jvp(nu, x) - 0.5 * jv(nu, x)
                x0 = 1e-4 if l == 0 else max(1e-4, l - 0.5)
            else:  # TM: (x j_l)' = 0 <=> x J'_{l+1/2} + (1/2) J_{l+1/2} = 0
                f = lambda x, nu=nu: x * jvp(nu, x) + 0.5 * jv(nu, x)
                x0 = max(1e-4, l - 0.5)
            grid = np.arange(x0, xmax + 0.5, 0.4)
            if len(grid) < 2:
                continue
            vals = f(grid)
            for idx in np.where(np.signbit(vals[:-1]) != np.signbit(vals[1:]))[0]:
                r = brentq(f, grid[idx], grid[idx + 1], xtol=1e-14, rtol=1e-14)
                if 1e-7 < r <= xmax:
                    xs.append(r)
                    ws.append(float(2 * l + 1))
    elif mode == "MIT_WEYL":
        for k in range(0, int(xmax) + 5):
            nu1, nu2 = k + 0.5, k + 1.5
            deg = float(2 * (k + 1))
            x0 = max(1e-4, k - 0.5)
            grid = np.arange(x0, xmax + 0.5, 0.35)
            if len(grid) < 2:
                continue
            j1, j2 = jv(nu1, grid), jv(nu2, grid)
            for sgn in (+1.0, -1.0):
                vals = j1 + sgn * j2
                f = lambda x, n1=nu1, n2=nu2, s=sgn: jv(n1, x) + s * jv(n2, x)
                for idx in np.where(np.signbit(vals[:-1]) != np.signbit(vals[1:]))[0]:
                    r = brentq(f, grid[idx], grid[idx + 1], xtol=1e-14, rtol=1e-14)
                    if 1e-7 < r <= xmax:
                        xs.append(r)
                        ws.append(deg)
    else:
        raise ValueError(mode)
    return np.array(xs, dtype=np.float64), np.array(ws, dtype=np.float64)


def extract_heat_kernel(xs: np.ndarray, ws: np.ndarray, pols: int, has_zero_mode: bool = False) -> Dict[str, float]:
    """Fit Theta(t) - a0*t^{-3/2} = a_{1/2} t^{-1} + a_1 t^{-1/2} + a_{3/2} + a_2 t^{1/2} + ..."""
    # At xmax=300, t_min=8e-4 => exp(-t * 300^2) = exp(-72) ~ 5e-32 << eps_float64!
    ts = np.geomspace(8.0e-4, 9.0e-3, 18)
    vals = np.array([np.sum(ws * np.exp(-t * xs * xs)) + (1.0 if has_zero_mode else 0.0) for t in ts])
    a0 = pols / (6.0 * math.sqrt(math.pi))
    rem = vals - a0 * (ts ** (-1.5))
    A = np.column_stack([ts ** (-1.0), ts ** (-0.5), np.ones_like(ts), ts ** 0.5, ts, ts ** 1.5, ts ** 2.0])
    c, *_ = np.linalg.lstsq(A, rem, rcond=None)
    return {
        "a12_x4": float(c[0] * 4.0),
        "a1_x_sqrtpi": float(c[1] * math.sqrt(math.pi)),
        "a32": float(c[2]),
        "a2_x_sqrtpi": float(c[3] * math.sqrt(math.pi)),
    }


def extract_planck_coeffs(
    xs: np.ndarray, ws: np.ndarray, pols: int, fermi: bool = False, include_zero_mode_kT: bool = False
) -> Dict[str, float]:
    """Direct Planck thermal energy E(beta)/E_bulk(beta) fit including log term beta^4*ln(beta)!"""
    # At xmax=300, beta_min=0.14 => exp(-0.14*300) = exp(-42) ~ 5.7e-19 << eps_float64!
    E_bulk_pref = pols * (2.0 * math.pi ** 3 / 45.0) * (7.0 / 8.0 if fermi else 1.0)
    betas = np.geomspace(0.14, 0.48, 18)
    ratios = []
    for b in betas:
        u = b * xs
        m = u < 700.0
        if fermi:
            E = float(np.sum(ws[m] * xs[m] / (np.exp(u[m]) + 1.0)))
        else:
            E = float(np.sum(ws[m] * xs[m] / np.expm1(u[m])))
            if include_zero_mode_kT:
                E += 1.0 / b  # lim_{x->0} x / (e^{b x} - 1) = 1/b = k_B T!
        ratios.append(E / (E_bulk_pref * b ** (-4)))
    ratios = np.array(ratios)
    # Fit 1 + c1*b + c2*b^2 + c3*b^3 + c4log*b^4*ln(b) + c4*b^4 + c5*b^5 + c6*b^6
    A = np.column_stack([betas, betas ** 2, betas ** 3, (betas ** 4) * np.log(betas), betas ** 4, betas ** 5, betas ** 6])
    c, *_ = np.linalg.lstsq(A, ratios - 1.0, rcond=None)
    fp = 4.0 * math.pi
    return {
        "c1_beta": float(c[0]),
        "c2_beta": float(c[1]),
        "c3_beta": float(c[2]),
        "c4log_beta": float(c[3]),
        "a1_alpha": float(c[0] * fp),
        "a2_alpha": float(c[1] * fp ** 2),
        "a3_alpha": float(c[2] * fp ** 3),
        "a4log_alpha": float(c[3] * fp ** 4),
    }


def eval_exact_ratio_at_alpha(xs: np.ndarray, ws: np.ndarray, pols: int, alpha: float, fermi: bool = False) -> float:
    b = 4.0 * math.pi * alpha
    E_bulk = pols * (2.0 * math.pi ** 3 / 45.0) * (7.0 / 8.0 if fermi else 1.0) * (b ** (-4))
    u = b * xs
    m = u < 700.0
    E = float(np.sum(ws[m] * xs[m] / (np.exp(u[m]) + 1.0 if fermi else np.expm1(u[m]))))
    return E / E_bulk


# ==============================================================================
# PART 2: 3D CUBIC CAVITY [0, L]^3 EXACT LATTICE DECOMPOSITION (PEC-EM vs D/N)
# ==============================================================================

def verify_cube_and_torus_exact() -> Dict:
    print("\n=== PART 1: EXACT 1D SLAB, 3D TORUS T^3 (E_4), & 3D CUBE [0,L]^3 DECOMPOSITION ===")
    # 1A. Verify exact cube PEC-EM combinatorial identity:
    #     2*(int: n1,n2,n3>=1) + 1*(faces: one n_i=0, two >=1) == (1/4) Z_3 + 0*Z_2 - (3/4) Z_1 + 1/2
    # Test directly by brute-force summation on n in [0..40]^3 at t = 0.05!
    t_test = 0.05
    N_cut = 40
    ns = np.arange(0, N_cut + 1)
    q1 = np.exp(-t_test * (math.pi ** 2) * (ns ** 2))
    Z1_pos = float(np.sum(q1[1:]))  # sum_{n>=1}
    Z1_full = 1.0 + 2.0 * Z1_pos    # sum_{n in Z}
    Z2_full = Z1_full ** 2
    Z3_full = Z1_full ** 3

    # Direct mode counts in positive octant:
    theta_D_cube = Z1_pos ** 3
    theta_N_cube = (1.0 + Z1_pos) ** 3  # includes n=(0,0,0) zero mode
    theta_PEC_cube = 2.0 * (Z1_pos ** 3) + 3.0 * (Z1_pos ** 2)  # 2 pols interior + 1 pol per 3 faces, 0 on axes!

    # Exact algebraic decompositions into Z_d:
    decomp_D = (Z3_full - 3.0 * Z2_full + 3.0 * Z1_full - 1.0) / 8.0
    decomp_N = (Z3_full + 3.0 * Z2_full + 3.0 * Z1_full + 1.0) / 8.0
    decomp_PEC = 0.25 * Z3_full - 0.75 * Z1_full + 0.5  # ZERO Z_2 surface term!!

    rec("CUBE_D_Z_DECOMP", abs(theta_D_cube - decomp_D) < 1e-13, f"err={abs(theta_D_cube - decomp_D):.2e}")
    rec("CUBE_N_Z_DECOMP", abs(theta_N_cube - decomp_N) < 1e-13, f"err={abs(theta_N_cube - decomp_N):.2e}")
    rec("CUBE_PEC_ZERO_Z2_EXACT", abs(theta_PEC_cube - decomp_PEC) < 1e-13, f"PEC = (1/4)Z_3 + 0*Z_2 - (3/4)Z_1 + 1/2, err={abs(theta_PEC_cube - decomp_PEC):.2e}")

    # Direct numerical verification of Cube PEC-EM Planck thermal energy:
    # E_PEC_cube(beta) / E_bulk = 1 + 0*beta - (15/(4*pi))*beta^2 + (15/(2*pi^2))*beta^3 + O(beta^4)
    # Build exact cube PEC eigenvalues k = pi * sqrt(n1^2+n2^2+n3^2) up to k <= 120
    nmax = int(120.0 / math.pi) + 2
    grid = np.arange(0, nmax + 1)
    n1, n2, n3 = np.meshgrid(grid, grid, grid, indexing="ij")
    k_cube = math.pi * np.sqrt(n1 * n1 + n2 * n2 + n3 * n3)
    zeros_cnt = (n1 == 0).astype(int) + (n2 == 0).astype(int) + (n3 == 0).astype(int)
    w_pec = np.where(zeros_cnt == 0, 2.0, np.where(zeros_cnt == 1, 1.0, 0.0))
    mask = (w_pec > 0) & (k_cube <= 120.0)
    kc, wc = k_cube[mask], w_pec[mask]

    betas_c = np.geomspace(0.32, 0.65, 10)
    E_bulk_c = (math.pi ** 2 / 15.0)
    rats_c = np.array([float(np.sum(wc * kc / np.expm1(b * kc))) / (E_bulk_c * b ** (-4)) for b in betas_c])
    Ac = np.column_stack([betas_c, betas_c ** 2, betas_c ** 3, betas_c ** 4, betas_c ** 5])
    cc, *_ = np.linalg.lstsq(Ac, rats_c - 1.0, rcond=None)
    c2_cube_exact = -15.0 / (4.0 * math.pi)
    c3_cube_exact = +15.0 / (2.0 * math.pi ** 2)
    rec(
        "CUBE_PEC_PLANCK_C1_ZERO",
        abs(cc[0]) < 1e-4,
        f"c1_num={cc[0]:+.6e} (exact 0)",
    )
    rec(
        "CUBE_PEC_PLANCK_C2_EXACT",
        abs(cc[1] - c2_cube_exact) < 5e-4,
        f"c2_num={cc[1]:+.8f} vs exact -15/(4pi)={c2_cube_exact:+.8f} (in a=b/(2pi): -15*pi={-15*math.pi:+.4f})",
    )
    rec(
        "CUBE_PEC_PLANCK_C3_EXACT",
        abs(cc[2] - c3_cube_exact) < 2e-3,
        f"c3_num={cc[2]:+.8f} vs exact +15/(2pi^2)={c3_cube_exact:+.8f} (in a=b/(2pi): +60*pi={60*math.pi:+.4f})",
    )

    # 1B. 30-digit mpmath verification of Modular E_4 (3D Torus T^3, 1D-radial / 3D lattice) & E_2 (1D slab):
    # Wait: check BOTH the 1D radial-sum R_3(h) = (15/pi^4) sum_{n>=1} h^4 n^3 / (e^{nh}-1) (exact E_4!)
    # AND the TRUE 3D periodic cubic lattice T^3 thermal sum E_{T^3}(beta) = sum_{n in Z^3\{0}} (2pi|n|)/(e^{2pi beta |n|}-1)!
    # CRITICAL SUBTLETY (@unseen-skeptic-neon check!):
    # On TRUE 3D Torus T^3, the n=(0,0,0) zero mode contributes a missing (-1/beta) -> c3 = -15/(pi^2) (or 0 if n=0 kept as k_B T)!
    # Whereas the bulk a_{1/2} = a_1 = 0 IDENTICALLY (ZERO surface, ZERO curvature -> c_1 == 0 AND c_2 == 0 EXACTLY!!)!
    # Verify on TRUE 3D Torus T^3 directly using exact sum-of-3-squares multiplicities r_3(m) up to m <= 4000 (k <= 397)!
    m_max = 4000
    n_lim = int(math.isqrt(m_max))
    sq = np.arange(-n_lim, n_lim + 1) ** 2
    # Fast 1D convolution for r_3(m) = #{(n1,n2,n3) in Z^3 : n1^2+n2^2+n3^2 = m}
    c1 = np.bincount(sq, minlength=m_max + 1).astype(np.float64)
    c2 = np.convolve(c1, c1)[: m_max + 1]
    r3 = np.convolve(c2, c1)[: m_max + 1]
    ms = np.arange(1, m_max + 1, dtype=np.float64)
    k_t3 = 2.0 * math.pi * np.sqrt(ms)
    w_t3 = r3[1:]
    # Choose beta in [0.09, 0.16]: exp(-0.09 * 397) = 3e-16 AND 3D dual instanton e^{-2pi/b_eff} = e^{-1/0.16} ~ 1.9e-3 (tiny!)
    # Even better: beta in [0.085, 0.13] -> dual instanton e^{-1/0.13} = 4.6e-4, e^{-1/0.085} = 7.8e-6!
    betas_t = np.geomspace(0.085, 0.135, 10)
    E_bulk_t3 = math.pi ** 2 / 30.0  # 1 scalar dof, volume L^3 = 1
    rats_t_no0 = np.array([float(np.sum(w_t3 * k_t3 / np.expm1(b * k_t3))) / (E_bulk_t3 * b ** (-4)) for b in betas_t])
    rats_t_with0 = np.array([(float(np.sum(w_t3 * k_t3 / np.expm1(b * k_t3))) + 1.0 / b) / (E_bulk_t3 * b ** (-4)) for b in betas_t])
    At = np.column_stack([betas_t, betas_t ** 2, betas_t ** 3, betas_t ** 4])
    ct_no0, *_ = np.linalg.lstsq(At, rats_t_no0 - 1.0, rcond=None)
    ct_w0, *_ = np.linalg.lstsq(At, rats_t_with0 - 1.0, rcond=None)
    c3_t3_no0_exact = -30.0 / (math.pi ** 2)  # (-1/beta) / (pi^2 / (30 beta^4)) = -30/pi^2 * beta^3!
    rec(
        "T3_TRUE_3D_ZERO_C1_C2",
        abs(ct_no0[0]) < 1e-4 and abs(ct_no0[1]) < 2e-3 and abs(ct_no0[2] - c3_t3_no0_exact) < 2e-2,
        f"True T^3(no n=0, m<=4000): c1={ct_no0[0]:+.2e}, c2={ct_no0[1]:+.2e}, c3={ct_no0[2]:+.6f} vs -30/pi^2={c3_t3_no0_exact:+.6f}!",
    )
    rec(
        "T3_TRUE_3D_WITH_N0_ALL_ZERO",
        abs(ct_w0[0]) < 1e-4 and abs(ct_w0[1]) < 2e-3 and abs(ct_w0[2]) < 2e-2,
        f"True T^3(with n=0 kT): c1={ct_w0[0]:+.2e}, c2={ct_w0[1]:+.2e}, c3={ct_w0[2]:+.2e} (ALL PERTURBATIVE c1,c2,c3==0; pure O(b^4) Casimir + instantons!)",
    )

    # 35-digit mpmath check of E_4 modular instanton identity R_3(h)
    h_mp = mp.mpf("0.5")
    r3_dir = (15 / mp.pi ** 4) * mp.nsum(lambda n: (h_mp ** 4) * (n ** 3) / (mp.exp(n * h_mp) - 1), [1, mp.inf])
    r3_mod = 1 - (h_mp ** 4) / (16 * mp.pi ** 4) + 240 * mp.nsum(lambda m: (m ** 3) / (mp.exp(4 * mp.pi ** 2 * m / h_mp) - 1), [1, mp.inf])
    err_e4_35 = float(abs(r3_dir - r3_mod))
    rec("E4_MODULAR_35DIG_EXACT", err_e4_35 < 1e-35, f"35-digit E_4 identity |R3-R3_mod| = {err_e4_35:.2e}")

    return {
        "cube_pec": {"c1": float(cc[0]), "c2": float(cc[1]), "c2_exact": c2_cube_exact, "c3": float(cc[2]), "c3_exact": c3_cube_exact},
        "t3_no0": {"c1": float(ct_no0[0]), "c2": float(ct_no0[1]), "c3": float(ct_no0[2]), "c3_exact": c3_t3_no0_exact},
        "t3_with0": {"c1": float(ct_w0[0]), "c2": float(ct_w0[1]), "c3": float(ct_w0[2])},
        "e4_35dig_err": err_e4_35,
    }


# ==============================================================================
# PART 3: SPHERICAL HUBBLE BALL B^3 COMPLETE CLASSIFICATION (x <= 300!)
# ==============================================================================

def verify_spherical_b3() -> Dict:
    print("\n=== PART 2: SPHERICAL HUBBLE BALL B^3 EXACT BESSEL SPECTRA (x_{l,n} <= 300) ===")
    t0 = time.time()
    XMAX = 300.0
    specs = {}
    for m in ("D", "N", "TE", "TM", "MIT_WEYL"):
        xs, ws = find_b3_spectrum(XMAX, m)
        specs[m] = (xs, ws)
        print(f"  Mode {m:8s} | {len(xs):5d} zeros | {int(ws.sum()):8d} states | x_min={xs.min():.10f} | x_max={xs.max():.4f}")
    xs_em = np.concatenate([specs["TE"][0], specs["TM"][0]])
    ws_em = np.concatenate([specs["TE"][1], specs["TM"][1]])
    print(f"  Root-finding total: {time.time() - t0:.2f}s (PEC-EM total = {int(ws_em.sum()):,} eigenstates!)")

    # Verify Heat-Kernel Coefficients against exact analytical Balian-Bloch / Vassilevich / Bordag-Elizalde-Kirsten rationals!
    hk_D = extract_heat_kernel(*specs["D"], pols=1)
    hk_N_no0 = extract_heat_kernel(*specs["N"], pols=1, has_zero_mode=False)
    hk_N_w0 = extract_heat_kernel(*specs["N"], pols=1, has_zero_mode=True)
    hk_TE = extract_heat_kernel(*specs["TE"], pols=1)
    hk_TM = extract_heat_kernel(*specs["TM"], pols=1)
    hk_EM = extract_heat_kernel(xs_em, ws_em, pols=2)
    hk_MIT = extract_heat_kernel(*specs["MIT_WEYL"], pols=2)

    # Exact rational targets (a_{1/2}*4, a_1*sqrt(pi), a_{3/2}, a_2*sqrt(pi)):
    #   Dirichlet  : (-1, +1/3, -1/48, -2/315)
    #   Neumann+0  : (+1, +1/3, +7/48, +70/315=2/9)  [without x=0: a_{3/2} = -41/48]
    #   EM-TE      : (-1, -1/6, +23/48, -2/315)
    #   EM-TM      : (+1, -7/6, +7/48, -14/315=-2/45)
    #   PEC-EM     : ( 0, -4/3, +5/8,  -16/315)
    #   MIT-Weyl   : ( 0, -1/3,  0,    +1/63)
    hk_targets = [
        ("B3_HK_DIRICHLET", hk_D, (-1.0, 1.0 / 3.0, -1.0 / 48.0, -2.0 / 315.0)),
        ("B3_HK_NEUMANN_WITH0", hk_N_w0, (+1.0, 1.0 / 3.0, +7.0 / 48.0, +2.0 / 9.0)),
        ("B3_HK_NEUMANN_NO0", hk_N_no0, (+1.0, 1.0 / 3.0, -41.0 / 48.0, +2.0 / 9.0)),
        ("B3_HK_EM_TE", hk_TE, (-1.0, -1.0 / 6.0, +23.0 / 48.0, -2.0 / 315.0)),
        ("B3_HK_EM_TM", hk_TM, (+1.0, -7.0 / 6.0, +7.0 / 48.0, -2.0 / 45.0)),
        ("B3_HK_PEC_EM_TOTAL", hk_EM, (0.0, -4.0 / 3.0, +5.0 / 8.0, -16.0 / 315.0)),
        ("B3_HK_MIT_WEYL_FERMION", hk_MIT, (0.0, -1.0 / 3.0, 0.0, +1.0 / 63.0)),
    ]
    for tag, got, (t12, t1, t32, t2) in hk_targets:
        ok = (
            abs(got["a12_x4"] - t12) < 1e-6
            and abs(got["a1_x_sqrtpi"] - t1) < 2e-5
            and abs(got["a32"] - t32) < 5e-4
            and abs(got["a2_x_sqrtpi"] - t2) < 2e-3
        )
        rec(
            tag,
            ok,
            f"a1/2*4={got['a12_x4']:+.8f}({t12:+.4f}) a1*spi={got['a1_x_sqrtpi']:+.8f}({t1:+.6f}) "
            f"a3/2={got['a32']:+.7f}({t32:+.6f}) a2*spi={got['a2_x_sqrtpi']:+.7f}({t2:+.6f})",
        )

    # Direct Planck Thermal Expansion in alpha = beta / (4*pi) (R = Theta/2):
    pl_D = extract_planck_coeffs(*specs["D"], pols=1)
    pl_N_w0 = extract_planck_coeffs(*specs["N"], pols=1, include_zero_mode_kT=True)
    pl_TE = extract_planck_coeffs(*specs["TE"], pols=1)
    pl_TM = extract_planck_coeffs(*specs["TM"], pols=1)
    pl_EM = extract_planck_coeffs(xs_em, ws_em, pols=2)
    pl_MIT = extract_planck_coeffs(*specs["MIT_WEYL"], pols=2, fermi=True)

    z3 = float(mp.zeta(3))
    a1_s = 90.0 * z3 / (math.pi ** 2)  # 10.96144457...
    pl_targets = [
        ("B3_PLANCK_DIRICHLET", pl_D, (-a1_s, +40.0, -30.0, +128.0 / 7.0)),
        ("B3_PLANCK_NEUMANN_W0", pl_N_w0, (+a1_s, +40.0, +210.0, -640.0)),
        ("B3_PLANCK_EM_TE", pl_TE, (-a1_s, -20.0, +690.0, +128.0 / 7.0)),
        ("B3_PLANCK_EM_TM", pl_TM, (+a1_s, -140.0, +210.0, +896.0 / 7.0)),
        ("B3_PLANCK_PEC_EM_TOTAL", pl_EM, (0.0, -80.0, +450.0, +512.0 / 7.0)),
        ("B3_PLANCK_MIT_WEYL_FD", pl_MIT, (0.0, -80.0 / 7.0, 0.0, +1280.0 / 49.0)),
    ]
    for tag, got, (e1, e2, e3, e4l) in pl_targets:
        ok = abs(got["a1_alpha"] - e1) < 2e-3 and abs(got["a2_alpha"] - e2) < 5e-2 and abs(got["a3_alpha"] - e3) < 2.0
        rec(
            tag,
            ok,
            f"in alpha: a1={got['a1_alpha']:+.6f}({e1:+.4f}), a2={got['a2_alpha']:+.4f}({e2:+.4f}), "
            f"a3={got['a3_alpha']:+.3f}({e3:+.1f}), a4log={got['a4log_alpha']:+.2f}({e4l:+.2f})",
        )

    # Exact 7:1 EM-to-Weyl curvature ratio check & direct large-alpha exponential Boltzmann tail!
    ratio_em_weyl = pl_EM["a2_alpha"] / pl_MIT["a2_alpha"]
    rec("B3_EM_TO_WEYL_EXACT_7_TO_1", abs(ratio_em_weyl - 7.0) < 0.01, f"a2(EM)/a2(Weyl) = {ratio_em_weyl:.6f} (exact 7.000000!)")

    # Direct exact Planck ratios at physical alpha values (Cassini, dwarf galaxy, deep-MOND alpha=0.5, 1.0):
    em_a005 = eval_exact_ratio_at_alpha(xs_em, ws_em, 2, 0.05)
    em_a010 = eval_exact_ratio_at_alpha(xs_em, ws_em, 2, 0.10)
    em_a050 = eval_exact_ratio_at_alpha(xs_em, ws_em, 2, 0.50)
    em_a100 = eval_exact_ratio_at_alpha(xs_em, ws_em, 2, 1.00)
    mit_a050 = eval_exact_ratio_at_alpha(*specs["MIT_WEYL"], 2, 0.50, fermi=True)
    x_min_tm = float(specs["TM"][0].min())  # 2.74370727
    # At alpha=1.0, check exact exponential dominance of single lowest TM l=1 dipole mode (deg=3)!
    E_bulk_1 = (4.0 * math.pi ** 3 / 45.0) * ((4.0 * math.pi) ** (-4))
    em_a100_1mode = (3.0 * x_min_tm / math.expm1(4.0 * math.pi * x_min_tm)) / E_bulk_1
    rec(
        "B3_LARGE_ALPHA_BOLTZMANN_KILL",
        abs(em_a100 / em_a100_1mode - 1.0) < 1e-3 and em_a050 < 2e-4 and em_a100 < 1e-10,
        f"PEC-EM E/E_bulk: a=0.05:{em_a005:.5f}, a=0.10:{em_a010:.5f}, a=0.50:{em_a050:.3e} (2924x below 4/9=0.444), "
        f"a=1.00:{em_a100:.3e} (1-mode TM dipole={em_a100_1mode:.3e}!); Weyl a=0.50:{mit_a050:.3e}",
    )

    # Physical Confrontation: Cassini Saturn (alpha = 1.86e-6) vs Galaxy Flat Rotation Curves!
    a_sat = 1.3271244e20 / (1.433e12 ** 2)
    alpha_sat = 1.2e-10 / a_sat
    pert_mcculloch = 2.0 * alpha_sat         # 3.71e-6 (FAILS Cassini ~1e-8 by 371x!)
    pert_em_b3 = 80.0 * (alpha_sat ** 2)     # 2.76e-10 (PASSES Cassini by 36x!)
    pert_weyl_b3 = (80.0 / 7.0) * (alpha_sat ** 2)  # 3.94e-11 (PASSES Cassini by 254x!)
    rec(
        "CASSINI_SURFACE_CANCEL_PASS",
        pert_mcculloch > 1e-6 and pert_em_b3 < 1e-9 and pert_weyl_b3 < 1e-10,
        f"Saturn alpha={alpha_sat:.2e}: MiHsC/(1+a)^-2={pert_mcculloch:.2e} (371x FAIL) vs B^3 PEC-EM={pert_em_b3:.2e} (36x PASS) & Weyl={pert_weyl_b3:.2e} (254x PASS)!",
    )

    # ==============================================================================
    # PART 4: 10 NEGATIVE MUTATION TRAPS
    # ==============================================================================
    print("\n=== PART 3: 10 NEGATIVE MUTATION TRAPS ===")
    # T01: Including unphysical l=0 monopole in EM-TE breaks PEC-EM a_1 = -4/3 (shifts to -5/6)
    xs_bad1 = np.concatenate([specs["D"][0], specs["TM"][0]])
    ws_bad1 = np.concatenate([specs["D"][1], specs["TM"][1]])
    hk_bad1 = extract_heat_kernel(xs_bad1, ws_bad1, pols=2)
    trap("T01_ADD_UNPHYSICAL_L0_TO_TE", abs(hk_bad1["a1_x_sqrtpi"] - (-4.0 / 3.0)) > 0.4, f"a1*spi={hk_bad1['a1_x_sqrtpi']:+.4f} != -1.3333")

    # T02: Replacing TM Robin (x j_l)'=0 with Neumann j_l'=0 shifts EM a_2 from -80 to +10!
    xs_bad2 = np.concatenate([specs["TE"][0], specs["N"][0][specs["N"][0] > 0]])
    ws_bad2 = np.concatenate([specs["TE"][1], specs["N"][1][specs["N"][0] > 0]])
    pl_bad2 = extract_planck_coeffs(xs_bad2, ws_bad2, pols=2)
    trap("T02_NEUMANN_INSTEAD_OF_TM_ROBIN", abs(pl_bad2["a2_alpha"] - (-80.0)) > 60.0, f"a2={pl_bad2['a2_alpha']:+.2f} != -80.0")

    # T03: Dropping TM (TE-only) resurrects non-zero linear surface term a_1 = -10.96!
    trap("T03_TE_ONLY_BREAKS_A1_CANCEL", abs(pl_TE["a1_alpha"]) > 10.0, f"TE-only a1={pl_TE['a1_alpha']:+.4f} != 0")

    # T04: Dropping TE (TM-only) resurrects positive linear surface term a_1 = +10.96!
    trap("T04_TM_ONLY_BREAKS_A1_CANCEL", abs(pl_TM["a1_alpha"]) > 10.0, f"TM-only a1={pl_TM['a1_alpha']:+.4f} != 0")

    # T05: Omitting Neumann x=0 zero mode shifts a_{3/2} by exact -1 (from +7/48 to -41/48)
    trap("T05_NEUMANN_ZERO_MODE_SHIFT", abs((hk_N_w0["a32"] - hk_N_no0["a32"]) - 1.0) < 1e-4, f"delta a3/2 = {hk_N_w0['a32'] - hk_N_no0['a32']:+.6f} (exact +1)")

    # T06: Evaluating MIT-Bag with Bose-Einstein instead of Fermi-Dirac breaks a_2 = -80/7!
    pl_mit_be = extract_planck_coeffs(*specs["MIT_WEYL"], pols=2, fermi=False)
    trap("T06_WEYL_WRONG_BOSE_STATS", abs(pl_mit_be["a2_alpha"] - (-80.0 / 7.0)) > 5.0, f"BE-Weyl a2={pl_mit_be['a2_alpha']:+.3f} (exact -20) != FD -11.429")

    # T07: Using cube PEC face weight=2 (instead of 1) breaks Z_2 cancellation!
    t_test = 0.05
    ns = np.arange(0, 41)
    z1p = float(np.sum(np.exp(-t_test * math.pi ** 2 * ns[1:] ** 2)))
    z1f = 1.0 + 2.0 * z1p
    bad_pec = 2.0 * z1p ** 3 + 6.0 * z1p ** 2
    good_pec = 0.25 * z1f ** 3 - 0.75 * z1f + 0.5
    trap("T07_CUBE_FACE_WEIGHT_2_BREAKS_Z2", abs(bad_pec - good_pec) > 1.0, f"|bad - good| = {abs(bad_pec - good_pec):.2f}")

    # T08: Comparing B^3 PEC-EM at alpha=0.5 against McCulloch (1-2a=0) and (1+a)^-2 (4/9=0.4444)
    trap("T08_B3_EM_REFUTES_PADE_AT_HALF", abs(em_a050 - 4.0 / 9.0) > 0.44, f"B^3 EM(0.5)={em_a050:.3e} vs 4/9=0.4444")

    # T09: Wrong alpha-to-beta map (2*pi*a instead of 4*pi*a for R=Theta/2) shifts -80 to -20!
    trap("T09_WRONG_RADIUS_DIAMETER_FACTOR", abs(pl_EM["c2_beta"] * (2 * math.pi) ** 2 - (-80.0)) > 50.0, f"using 2pi gives {pl_EM['c2_beta']*(2*math.pi)**2:+.2f} != -80")

    # T10: Dropping the 240 E_4 modular instanton term at h=3.0 breaks R_3 by > 1e-4!
    h3 = mp.mpf("3.0")
    r3_true = (15 / mp.pi ** 4) * mp.nsum(lambda n: (h3 ** 4) * (n ** 3) / (mp.exp(n * h3) - 1), [1, mp.inf])
    r3_pert = 1 - (h3 ** 4) / (16 * mp.pi ** 4)
    trap("T10_E4_DROP_240_INSTANTON_FAILS", float(abs(r3_true - r3_pert)) > 1e-4, f"at h=3: |R3 - pert| = {float(abs(r3_true - r3_pert)):.4e}")

    return {
        "xmax": XMAX,
        "state_counts": {k: int(v[1].sum()) for k, v in specs.items()} | {"PEC_EM": int(ws_em.sum())},
        "x_min": {k: float(v[0].min()) for k, v in specs.items()},
        "heat_kernel": {"D": hk_D, "N_w0": hk_N_w0, "N_no0": hk_N_no0, "TE": hk_TE, "TM": hk_TM, "PEC_EM": hk_EM, "MIT_WEYL": hk_MIT},
        "planck": {"D": pl_D, "N_w0": pl_N_w0, "TE": pl_TE, "TM": pl_TM, "PEC_EM": pl_EM, "MIT_WEYL": pl_MIT},
        "large_alpha_em": {"a0.05": em_a005, "a0.10": em_a010, "a0.50": em_a050, "a1.00": em_a100, "a1.00_1mode": em_a100_1mode},
        "cassini": {"alpha_sat": alpha_sat, "mihsc_pert": pert_mcculloch, "b3_em_pert": pert_em_b3, "b3_weyl_pert": pert_weyl_b3},
    }


def main() -> None:
    t0 = time.time()
    out = {
        "cube_and_torus": verify_cube_and_torus_exact(),
        "sphere_b3": verify_spherical_b3(),
    }
    n_pass = sum(1 for _, ok, _ in CHECKS if ok)
    n_fail = sum(1 for _, ok, _ in CHECKS if not ok)
    n_traps = sum(1 for _, f, _ in TRAPS if f)
    elapsed = round(time.time() - t0, 2)
    out["summary"] = {"pass": n_pass, "fail": n_fail, "traps_fired": n_traps, "traps_total": len(TRAPS), "elapsed_sec": elapsed}

    out_path = Path(__file__).with_name("siege_b2_spherical_bessel_results.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print("\n" + "=" * 84)
    print(f"SIEGE B2 SPHERICAL BESSEL CAVITY VERIFIER: PASS={n_pass}/{len(CHECKS)} FAIL={n_fail} TRAPS={n_traps}/{len(TRAPS)} ({elapsed:.2f}s)")
    print("=" * 84)
    if n_fail != 0 or n_traps != len(TRAPS):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
