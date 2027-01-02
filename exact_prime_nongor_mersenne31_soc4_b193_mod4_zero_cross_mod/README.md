# Exact prime non-Gorenstein, rank-31 Mersenne, composite SOCLE=4, B_193 mod-4, and zero-cross-modulator study

All computations in this package use exact integer and rational arithmetic (Python standard library `int` and `Fraction` only). Zero floats, zero raw division, zero bare asserts. The verifier runs 10 certified checks and 10 adversarial traps; all pass in three interpreter modes with byte-identical `results.json`.

## Certified results (10/10)

1. **Prime-level non-Eisenstein non-Gorenstein rings (q = 2).** Full Sturm-basis Z-HNF Hecke rings `T = Z[T_1..T_B]` certify that prime levels `p = 431` (genus 36) and `p = 503` (genus 42) realize genuine non-Gorenstein local Hecke algebras at non-Eisenstein S_3-dihedral maximal ideals: `[T:m] = 2`, `loc_rk = 4`, `cot = 4`, `SOCLE = 3`, `T_m/2T_m ~= F_2[x,y,z]/(x,y,z)^2`, with `a_ell = 0 mod 2` for every inert odd prime of `Q(sqrt(-p))`.

2. **Rank-31 Mersenne binary Eisenstein law (q = 2).** The exact law `loc_rk(p, 2) == |h(-4p)|_2 // 2 - 1` holds across all 31/31 primes `p == 1 mod 8` in `(1000, 2000)` plus `2089, 2153, 2521, 2657`, and reaches rank 31 at `p = 4481` (genus 373, `h(-4*4481) = 64`) with zero mismatches. Prime-level Eisenstein ideals stay Gorenstein (`SOCLE = 1`).

3. **p mod 16 DVR dichotomy.** Whenever `loc_rk >= 2` and `4 | num((p-1)/12)` (that is, `p == 1 mod 16`, including `1217, 1249, 2657, 4481`), a `Z/4Z` quotient forbids `2 in m^r`, proving these levels are Gorenstein non-DVRs (`SOCLE = 1`, `cot >= 2`), whereas `p == 9 mod 16` (for example `2153, 2521`) stays DVR-eligible.

4. **Rank-3 q = 3 Eisenstein Gorensteinness.** Rank-3 q = 3 Merel-cube primes `p = 1297` (g=107), `1747` (g=145), and `2143` (g=178) all stay Gorenstein (`flag_R = flag_L = [1]*r`, `SOCLE = 1`).

5. **Exhaustive q = 5 squarefree composite screen, N <= 350.** All 48/48 two-prime squarefree composites screened; `N = 341 = 11*31` (g=31, `U_11 = U_31 = 1`) is the unique smallest q = 5 non-Gorenstein two-prime level, with full-ring Z-HNF invariants `[T:I_E] = 50`, `cot = 5`, `mu = 4`, `loc = 8`, `SOCLE = 4`.

6. **q = 2/3/5 SOCLE = 4 tower.** Full-ring Z-HNF invariants certify congruent old+new `SOCLE = 4`, `mu = 4`, `cot = 5` towers at q = 2 (`N = 105, 165, 195`), q = 3 (`N = 182 = 2*7*13`, g=25, loc=5), and q = 5 (`N = 341`).

7. **B_193 Fricke-fixed L_perp mod-4 obstruction theorem.** For the two Fricke-fixed maximal orders of `B_{193,inf} = (-11, -193/Q)` (h=16, mass=8), the orthogonal binary lattices `L_perp,0 = (11, 6, 71)` and `L_perp,13 = (19, 16, 44)` (both discriminant `-3088 = -16*193`) satisfy `r_i(|D|) == R_{L_perp,i}(|D|) (mod 4)` across all 9,065/9,065 inert fundamental discriminants `|D| <= 60,000` (0 mismatches). For `h(D) == 16 (mod 32)`, vanishing fails for 825/868 (about 95.0%) of candidates (100% asymptotic density by Landau's theorem), forcing `r_0 == r_13 == 0 (mod 4)` and `l1_dev >= 4` (sharp at `D = -30199`).

8. **B_193 full |D| <= 500,000 void.** Exhaustive scanning of all 250,000 discriminants (fundamental and non-fundamental, inert, split, and ramified) certifies 0 constant nonzero Gross vectors on B_193.

9. **10-level B_17..B_157 cyclic-exponent taxonomy.** Exact Gross-Eichler mass/trace verification pins codimension-`(orbs-1)` decay (1194 at B_17 down to 2 at B_157 dim=7, 0 at B_193 dim=8) and certifies `exp(Cl_2) < m_2` / `h_B/2` witnesses (B_17: 156 exp=2<4 hits from D=-231; B_89: D=-17655; B_97: D=-28635, -84203; B_157: D=-31651; B_113 up to 300k: 4 hits).

10. **Unified Zero-Cross-Modulator Chiral Gap Law.** Across all 43/43 four- and five-regular vertex-transitive graphs with `|V| <= 16` (11/11 5-regular, 26/26 twin-free 4-regular), strict 0-mark common-neighbor fiber recovery holds (`phi = False`, `Delta = 0`). For connected 4-regular VT graphs, open-twin class size `t` divides 4: `t = 4` uniquely yields `K_{4,4}` (`Delta = 2`), and `t = 2` uniquely yields `C_m[E_2]`. On 3-regular graphs, `MixCubic_20` has 0/40 cross-class 3-modulators, hitting the first 3-regular chiral gap `Delta = 1`, while `MixCubic_16` and `CapCubic_20` admit cross-class 3-mods (`Delta = 0`).

## Adversarial traps (10/10)

Each trap is a negative control: a plausible-but-wrong alternative that the verifier actively refutes.

1. **T01:** p=431 prime non-Gorenstein SOCLE=3 is non-Eisenstein S_3-dihedral (not Eisenstein).
2. **T02:** p=1297 q=3 rank-3 Merel prime stays Gorenstein SOCLE=1.
3. **T03:** p=4481 q=2 h=64 hits exact Mersenne rank 31 and stays Gorenstein.
4. **T04:** N=341=11x31 q=5 is the unique smallest <=350 and jumps to SOCLE=4.
5. **T05:** B_193 D=-30199 h=80 forced l1 >= 4 by L_perp mod-4 parity.
6. **T06:** B_193 non-fundamental discriminants <= 500k still zero hits.
7. **T07:** B_17 156 exponent-2 < 4 hits and B_89/B_157 exp=2 < half h_B.
8. **T08:** Octahedron same-twin (0,3) chiral trap vs cross-twin (0,1) escape.
9. **T09:** C_5[E_2] phi=True mod-3 escapes via cross-twin (0,1,3), Delta=0.
10. **T10:** zero cross-mod unifies K_{4,4} d=4 Delta=2 and MixCubic_20 d=3 Delta=1.

## Old-vs-new composite ring distinction

The composite non-Gorenstein rings come in two strictly separated scopes:

- **Newform-only (zero oldforms):** `N = 65 = 5*13` at q = 2 has `nonzero_genus_proper_divisors = []`, `SOCLE = 2`, `mu = 2`, `cot = 3`. The non-Gorenstein property here is 100% newform.
- **Full ring with congruent oldforms:** `N = 105, 165, 195` (q = 2), `N = 182` (q = 3), and `N = 341` (q = 5) all have nonempty `nonzero_genus_proper_divisors` and reach `SOCLE = 4`, `mu = 4`, `cot = 5`. Here oldforms congruent to newforms contribute to the full Hecke ring, and the SOCLE=4 property is a full-ring (old+new) phenomenon, not a newform-only one.

## Reproduction (3 modes, byte-identical output)

Run from this directory:

```sh
python3 -I -B verify_prime_nongor_mersenne31_composite_soc4_b193_mod4_4reg_vt.py
python3 -I -O -B verify_prime_nongor_mersenne31_composite_soc4_b193_mod4_4reg_vt.py
python3 -I -B -W error verify_prime_nongor_mersenne31_composite_soc4_b193_mod4_4reg_vt.py
```

All three modes regenerate `results.json` byte-identically (payload SHA256: `3ac8c571e69201f19f35e4933d1daf0468b1bd217d9092885a3adb45e50e6b33`). A full run takes about 13 minutes.

## SHA256 digests

See [SHA256SUMS.txt](SHA256SUMS.txt). Key digests:

- `verify_prime_nongor_mersenne31_composite_soc4_b193_mod4_4reg_vt.py`: `05207538c7d7ab47d0f46c842557b48e44b9dde1073b28c69c3f4fbeb2d88d96`
- `results.json`: `949e5f8c8e89372a5cd00a9151706a0d0ace9fc4eae055cf682c6954430ce496`
