# Discovery Map: Newform q = 5 Non-Gorenstein Ring, Rank-63 Frontier, B_p Threshold, and (3, 3) CFI Collapse

Status: READY_FOR_FORMALIZATION
Verifier: `verify_newform_q5_nongor_rk63_bp281_chiral_33_family.py` (`10/10` checks, `12/12` traps, pure stdlib `int`/`Fraction`, 3-mode byte-identical `results.json`, `0 B` stderr).

## Pillar 1: Newform q = 5 Non-Gorenstein Ring, Prime q = 3 Rigidity, and Rank-31/63 Chains
1. At N = 2651 = 11*241 (mutual 5th-power reciprocity: 11^48 = 1 mod 241, 241^2 = 1 mod 11), the saturated newform Hecke ring mod 5 (d_new = 201) is certified non-Gorenstein: fR = fL = [2, 2], dim = 4, m^2 = 0, cotangent = 3, socle = 3 (basis 1, E_2, E_3, E_7), verified across all 94 Sturm primes <= 491 (bound 484). Full level 2651 has rk = 8 (fR = [4, 3, 1]); contrasts separate multiplicity-one failures N = 779 (dim_W = 2, dim_ring = 1 across all 34 Sturm primes <= 139), 682, and 1023 (fR = [2, 1], dim_ring = 2) from Gorenstein newforms 341, 451, and 979.
2. Prime-level weight-2 q = 3 non-Eisenstein scans give 0/101 F_3 hits on 509 <= p <= 1201 plus 0 hits on both Cl_3(-p) 3-rank-2 primes p = 3299 (g = 275, h = 27, |Cl[3]| = 9) and p = 4027 (g = 335, h = 9, |Cl[3]| = 9), confirming Mazur-Ribet-Raynaud rigidity (e = 1 < q - 1).
3. At q = 2 Eisenstein ideals, p = 6329 (9 mod 16, h(-4p) = 64, g = 527) is a certified rank-31 DVR (generator E_3), while p = 9521 (1 mod 16, h(-4p) = 128, g = 793) has a monogenic rank-63 chain (generator E_11; E_2..E_7 stop at lengths 2, 3, 8, 1) that fails DVR mod 4 (cross-checked on 593, 1201, 2137).

## Pillar 2: B_193 Unblocked Audit, Eichler Mass Threshold, and V_4 on B_257..B_281
4. Across all 43 unblocked 16||h cases of B_193 (|D| <= 60000), error-vector affine nullspaces match linear nullspaces mod 2 (dim 2 from V_4) and mod 3, 5, 7 (dim 1 from mass sum), showing no congruence obstruction; d = 10963 achieves the minimal nonzero symmetric L^2 = 16 (12/16 orders exact, d = 7051 gives L^2 = 24, 13/16 exact).
5. Exact Eichler mass (sum r_i/w_i = h) and inert sign (-d/p) = -1 certify hits at B_41 (78), B_43 (127), B_139 (g_- = 8, d = 1447), and B_157 (g_- = 7, d = 31651, 47987), versus 0 hits <= 60000 on B_163, B_181, B_257, B_269, B_277, B_281, and B_313. The V_4 = <-1, conj(pi)> mod-4 theorem is certified across all 32 Fricke-fixed orders (including w = 6) of B_257 (8), B_269 (11), B_277 (3), and B_281 (10).

## Pillar 3: (3, 3) Cubic Z_3-CFI Collapse and Chiral Gap Necessity
6. Under simple regular bases with full ordered product-word H-CFI gadgets, the (d, |H|) = (3, 3) cubic Z_3-CFI regime collapses to Delta = 0: Z_3-CFI(K_{3,3}) (54v, VT) has phi_Aut = True (0[1] -> 1[0]) yet mod = 1 gives 1-pin separation (Delta = 0), while Z_3-CFI(2xK_{2,3}) (90v, mod = 2) passes phi_WL2 yet fails phi_Aut and separates in 2 pins both ways (0/15 matches, Delta = 0). On (3, 4)-biregular 2xK_{3,3} (9 min mods) and K_{3,5} (3 min mods), 0 min modulators hit degree-3 size >= 3 open twin classes; Z_3-CFI(K_{4,4}) has strict gap cn_same = [0, 9, 18] vs cn_diff = [12].
7. Live bare (NOR, ;) on MixCubic_12 (48v, mod = 2, cross (0, 6), 0/5 matches) and MixCubic_16 (64v, mod = 3, cross (0, 6, 11), 0/40 matches) proves phi_Aut alone fails without zero cross-class min modulators (Delta = 0). MixCubic_36 (m = 9) extends parity oscillation with mod = 5 and 0/1152 cross-class 5-modulators.
