# Discovery Map: Newform Odd-q Non-Gorenstein Rings, V_4 Quaternion Parity, and Chiral CFI Boundaries

Status: READY_FOR_FORMALIZATION
Verifier: `verify_newform_oddq_nongor_p9mod16_dvr_b193_proof_chiral_45reg.py` (`10/10` checks, `11/11` traps, pure stdlib `int`/`Fraction`, 3-mode byte-identical `results.json`, `0 B` stderr).

## Pillar 1: Newform q = 3 Non-Gorenstein Rings, Raynaud Barrier, and p = 9 mod 16 DVRs
1. Saturated newform Hecke algebras mod 3 at N = 1267 = 7*181 (d_new = 91, dim = 5, cot = 3, socle = 3) and N = 1387 = 19*73 (d_new = 109, dim = 7, cot = 2, socle = 2) are certified non-Gorenstein (double centralizer closed). Oldform levels 133, 247, 182 collapse on the new subspace (socle 1 or 0), N = 1339 = 13*103 is Gorenstein (dim = 7, cot = 2, socle = 1), and 12 smaller levels have socle 1.
2. Prime-level non-Eisenstein weight-2 Hecke rings mod 3 have 0/92 F_3 hits for 11 <= p <= 503 and 0 F_9 hits for p <= 199, matching the Mazur-Ribet-Raynaud bound e = 1 < q - 1 for odd q >= 3. At q = 2 (e = 1 = q - 1), p = 431 gives a 4-dimensional m^2 = 0 ring (fR = fL = [2, 2], cot = 3, socle = 3).
3. At q = 2 Eisenstein ideals of prime level p = 1 mod 8 with 8 | h(-4p), all 15 tested p = 9 mod 16 primes up to 1657 plus 2137 are true DVRs (5 of rank 15; p = 2137 refines from [4, 3] at ell <= 13 to rank-7 DVR at ell <= 29), while all tested p = 1 mod 16 primes (113, 257, 593, 1201) fail DVR by the Z/4Z quotient obstruction.

## Pillar 2: Algebraic V_4 Fricke Parity Proof and Next Zero-Hit Quaternion Algebras
4. On every Fricke-fixed maximal order O_i of B_p (p = 1 mod 4), V_4 = <-1, conj(pi)> (N(pi) = 4p) splits Gross lattice points into 4-orbits off Z*pi union L_perp, 2-orbits in L_perp, and 2 fixed points at n = 4p*s^2, proving r_i(n) = R_{L_perp,i}(n) + 2*1_{n=4p*s^2} (mod 4). Certified across all 13 Fricke-fixed orders of B_193 (2), B_229 (5), and B_241 (6), with 0 mod-4 mismatches on B_193 inert |D| <= 60000.
5. On B_193 (|D| <= 60000), 825/868 exact 16||h cases are L_perp-blocked; the 43 unblocked cases show no mod-8 bias ({0: 21, 4: 22}), 4 simultaneous fixed-order hits (closest miss d = 10963), and 0 global hits. Both B_229 (91/91 L_perp-blocked) and B_241 (1598 candidates, 424 parity-blocked, 543/543 L_perp-blocked) also have 0 hits for |D| <= 60000.

## Pillar 3: Chiral CFI Separation, K_{4,4} 4-Regular Uniqueness, and (d, |H|) Boundary
6. MixCubic_{4m} oscillates by parity for m = 3..8 (0 cross-class min modulators at odd m = 5, 7; nonzero at even m = 4, 6, 8). Bare (NOR, ;) on MixCubic_20 (80v CFI) certifies Aut-mixing (0[2] -> 1[0]), 0->1 3-pin collision, 1->0 3-pin separation (24 orbits), rail flip 4-mod trap (0, 2, 5, 10), and 0->1 4-pin separation (0, 2, 8, 14 across 64 orbits), giving k*_{0->1} = 4, k*_{1->0} = 3, Delta = 1.
7. Zero cross-class min modulators do not force Delta > 0: a 16v cubic of four K_{2,2} squares (4 min modulators, 0 cross-class) has 0/8 twin-pair matching closures (versus 10/10 on MixCubic_20), fails at phi_WL2 = False, and gives Delta = 0. On 4-regular graphs, K44-2e+v (9v) and A_10v_closedC4 (10v, unique min mod [0, 1]) pass phi_WL2 yet fail phi_Aut (Delta = 0); among C_m[E_2] (m = 3..12), K_{4,4} is the unique gap > 0 graph.
8. Regular base-gadget mixing obeys (d - 2)*|H| <= d, allowing only (d, |H|) in {(3, 2), (3, 3), (4, 2)}. Verified directly on 5-regular Z_2-CFI (including the k = 4, s = 2 trap G_5_s2: cn_same = [8, 24], cn_diff = [8], 2-WL overlap empty) and K_{3,3} H-CFI across Z_3, Z_4, S_3, and Q_8.
