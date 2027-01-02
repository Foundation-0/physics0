# Universal Dual-Floor Dihedral HCF Mod-2 Collision Law, Exact [[144,14,14]] / [[180,12,12]] Distance Closure, and the S_16 / S_17 / S_21 Hecke Tower

This directory contains a single self-contained, pure-stdlib Python verifier
(`verify_dihedral_hcf_congruence_p401_p577_w8_exact_d14_s16_s17.py`) plus its
deterministic machine-readable output (`results.json`). The suite uses exact
integer / rational / bit-packed F_2 arithmetic only: zero floats, zero bare
asserts, zero external dependencies, fully deterministic.

## Contents

1. **Universal Dual-Floor Dihedral Hilbert Class Field (HCF) Mod-2 Collision Law**
   for `p in {229, 257, 401, 577}`.

   For primes `p == 1 (mod 8)` with an odd prime `r | h(Q(sqrt(p)))` and
   `2 | m_p`, the minus-part mod-2 Hecke module carries the exact
   `phi(r)`-dimensional semisimple dihedral `D_r` HCF module
   `ker(Phi_r(T_2))`. Every inert or principal-split prime hits
   `v_2 >= v_2(m_p) + phi(r)`, while every non-principal split prime is a unit
   at `Phi_r` yet fails the good-prime condition at `m_E`, forcing the exact
   universal single-prime overshoot `2^{min(phi(r), Delta_Mazur)} * m_p`.
   In every case the overshoot is cured by an explicit two-prime principal
   generator `gamma` with exact HNF equality `(gamma * M)_2 == (I_E * M)_2`,
   while `T_{m_E}` stays strictly Gorenstein (1-dimensional socle via Nakayama
   plus faithfulness):

   - `p = 229` (`h = 3`, `m = 19` odd, `2` inert control): the `F_2` HCF prime
     still exists mod 2 with `21/21` primes matching
     `Cl(Q(sqrt(229)))`; zero Eisenstein collision (`gcd = 19 = 1 * m`).
   - `p = 257` (`h = 3`, `m = 64`, `v_2 = 6`): `F_4` (`Phi_3`),
     `min(2, 5) = 2` giving `4 * m = 256`;
     `gamma = (T_7 - 8) + (T_2 - 3)` (`v_2 = 6`); Gorenstein `Z_2`-rank `7`,
     1D socle.
   - `p = 401` (`h = 5`, `m = 100`, `v_2 = 2`, pure 21D `S_21`): `F_16`
     (`Phi_5`) with `21/21` primes matching the `D_5` HCF. Dual-floor split
     escape: inert primes (`3, 19, 23`) hit `16 * m` (`v_2 = 6`) while the
     non-principal split prime `ell = 41` dodges `F_16` down to
     `4 * m = 400` (`v_2 = 4`), refuting the naive `16x` single-prime floor.
     `gamma = (T_19 - 20) + (T_5 - 6)` (`v_2 = 2`); smooth DVR
     `T_{m_E} == Z_2` (rank `1`, 1D socle).
   - `p = 577` (`h = 7`, `m = 48`, `v_2 = 4`): conjugate `F_8 x F_8`
     (`21/21` primes match on BOTH factors). Inert `T_7 - 8` hits `64 * m`
     (`v_2 = 10`) versus split `T_2 - 3` at `4 * m` (`v_2 = 6`), giving exact
     `gcd = 192 = 4 * m`. `gamma = (T_7 - 8) + (T_3 - 4)` (`v_2 = 4`);
     Gorenstein `Z_2`-rank `3`, 1D socle.

2. **Exact Distance Closure and `O(19, 3)` Abelian-BB Taxonomy.**

   Sound Meet-in-the-Middle plus Pigeonhole Multi-Index Hashing (MIH) proofs
   that check BOTH `H_X` and `H_Z` explicitly, without assuming `k/2` rank
   equality:

   - `Z_12 x Z_6`, weight `8`, girth `6`: EXACT `[[144, 14, 14]]`
     (`d_X = d_Z = 14`, BPT `= 343/18 = 19.06`) and EXACT `[[144, 16, 12]]`
     (`d_X = d_Z = 12`, BPT `= 16.00`), closing the earlier distance interval.
     `Z_24 x Z_3` also achieves `[[144, 16, <= 12]]`.
   - Orbit-Stabilizer taxonomy on composite Eichler `O(19, 3)` prisms
     (weight `6`, girth `6`):
     - `O(19, 3) x Z_15`: EXACT `[[180, 12, 12]]`, strictly non-2BGA
       (`|Aut| = 45 < 90`).
     - `O(19, 3) x Z_20`: `[[240, 16, <= 12]]`, strictly non-abelian-BB
       (`|Aut| = 120`, `|Z| = 30`).
     - `O(19, 3) x (Z_12 x Z_2)`: `[[288, 16, <= 12]]`; honest finding:
       `|Aut| = 288` contains a unique regular abelian subgroup of order `144`.

3. **Unbroken `C_1..S_17` Symmetric Hecke Tower plus first `S_21`.**

   First `S_16` (`463a`), first `S_17` (`349b`, `373b`), and bonus `S_21`
   (`401b`), certified with exact Jordan/Dedekind Frobenius witnesses, Bareiss
   discriminants, local Euler factors at `2`, and `71/71` exact Q-Sturm
   Ramanujan roots inside `(-1131/400, +1131/400)`.

## Running

From the repository root:

```
python3 -I -B research/dual_floor_dihedral_hcf_exact_144_14_14_s16_s17_s21/verify_dihedral_hcf_congruence_p401_p577_w8_exact_d14_s16_s17.py
```

The script prints a single PASS/FAIL line with check and trap counts plus a
payload SHA-256, and rewrites `results.json` next to itself deterministically.
It also runs under `python3 -I -O -B` and `python3 -I -B -W error` with
byte-identical stdout. Current result: `VERIFICATION PASS: checks=10/10,
traps=8/8`.
