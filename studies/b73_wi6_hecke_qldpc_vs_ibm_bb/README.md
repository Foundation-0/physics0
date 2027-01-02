# Exact Eichler W = I_h Symmetry, From-Scratch B_73, High-Distance Brandt / Paley Quantum CSS LDPC Codes vs IBM Bivariate-Bicycle Baselines, and F_2-Eigenvector Lifted-Product Distance Obstruction

Exact rational and F_2 verification suite covering three pillars: (1) the exact Eichler symmetry theorem `W = I_h <=> p == 1 (mod 12)` across eight from-scratch definite quaternion Brandt algebras plus full from-scratch construction and decomposition of `B_{73,inf}`, (2) high-distance Brandt / Ramanujan Paley(5) / dihedral Quantum Tanner CSS LDPC codes benchmarked head-to-head against IBM Bivariate-Bicycle baselines, and (3) an exact F_2-eigenvector lifted-product distance obstruction theorem.

Everything is computed from scratch in pure Python stdlib using `int` and `Fraction` arithmetic only: zero floating-point values, zero raw int/int true division, zero bare asserts, zero random imports, zero hardcoded Brandt matrices, zero external dependencies.

## Files

| File | Purpose |
|---|---|
| `verify_b73_wi6_hecke_tanner_vs_ibm_bb_qldpc.py` | Self-contained exact verifier (10 core checks, 8 adversarial traps) |
| `results.json` | Canonical deterministic output of the verifier (sorted keys, exact rationals as strings) |
| `README.md` | This document |

## Pillar 1: Exact Eichler W = I_h <=> p == 1 (mod 12) Theorem and From-Scratch B_{73,inf}

Across eight from-scratch definite quaternion algebras (`p in {13, 37, 41, 53, 61, 67, 71, 73}`), Eichler's optimal embedding counts `e_4 = (1 - (-4/p))/2`, `e_6 = (1 - (-3/p))/2` and class number `h(p) = (p-1)/12 + e_4/2 + 2*e_6/3` force all left-order unit groups `u_i = 2` (strict symmetry `W = I_h`, i.e. `B_p(l)^T = B_p(l)`, and automatic exact CSS X/Z duality `P H_X Q = H_Z` giving `d_X = d_Z`) **if and only if** `p == 1 (mod 12)`. The primes `13, 37, 61, 73` (all `== 1 mod 12`) give `W = I_h` with units `[2]*h`; the primes `41, 53, 67, 71` fail with unit groups containing 4 or 6.

`B_{73,inf} = (-7, -73/Q)` is reconstructed from scratch: `disc = 5329`, `h = 6`, units `[2]*6`, mass `3`, `W = I_6`. It decomposes via `B(73)` into `J_0(73)` as `73a1` (elliptic curve `y^2 + xy = x^3 - x^2 - x`, `disc = +73`, 5/5 live `F_l` point-count match at `l in {2, 3, 5, 7, 11}`) plus a new 2D `Q(sqrt(13))` abelian surface (`73b`, `W = -1`, `disc = 13`) plus a 2D `Q(sqrt(5))` surface (`73c`, `W = +1`, `disc = 5`), with zero collision on `D_K = 148` or `D_K = 257`. Certified by Q-Sturm (all degree-5 Hecke spectra strictly inside the Ramanujan box at five primes), a joint 2D commuting Sylvester-Hankel certificate with inertia `(5, 0, 0, 1)` quadrants `(mm, mp, pm, pp) = (1, 0, 0, 5)`, and a degree-10 palindromic `Z[u]` Ihara-Bass Riemann-hypothesis check at `l = 2, 3`.

## Pillar 2: High-Distance Brandt / Paley / Quantum Tanner Codes vs IBM Bivariate-Bicycle Baselines

IBM baselines are rebuilt exactly from scratch over `F_2`: `[[72, 12, 6, 6]]` (`w = 6`, girth `6`, exact distance, BPT `= k*d^2/n = 6`) and `[[90, 8, d in [7, 10]]]` (`w = 6`, girth `6`, certified lower bound `d >= 7` plus an explicit weight-10 witness, BPT `= 196/45` at `d = 7` and `80/9` at `d = 10`).

Side-by-side comparison (BPT `= k*d^2/n`; `d` exact unless a certified lower bound plus explicit witness is noted):

| Code | n | k | d | check weight w | Tanner girth | BPT | vs IBM [[72,12,6]] |
|---|---|---|---|---|---|---|---|
| IBM BB baseline | 72 | 12 | 6 exact | 6 | 6 | 6 | baseline |
| IBM BB baseline | 90 | 8 | 7..10 (lb 7 + wt-10 witness) | 6 | 6 | 196/45 (d=7), 80/9 (d=10) | peak w=6 BPT 80/9 = 8.89 |
| B_73 BB Z_2 x Z_3 | 72 | 8 | 8 exact | 9 | 4 | 64/9 = 7.11 | +33% d, +18.5% BPT at same n=72 |
| B_73 BB Z_3 x Z_3 | 108 | 16 | 7 (lb 7 + wt-7 witness) | 9 | 4 | 196/27 = 7.26 | beats k, d, and BPT |
| B_73 cyclic m=6 | 72 | 8 | 6 exact | 7 | - | 4 | ties d, loses BPT |
| B_61 BB Z_2 x Z_3 | 60 | 2 | 8 exact | 8, 10 | 4 | 32/15 | high d, low rate |
| Paley(5) lift m=2 | 40 | 8 | 4 exact | 10 | - | 16/5 | - |
| Paley(5) lift m=3 | 60 | 8 | 6 exact | 10 | - | 24/5 | - |
| Paley(5) lift m=4 | 80 | 8 | 8 exact | 10 | 4 | 32/5 = 6.4 | beats d and BPT |
| Paley(5) lift m=5 | 100 | 8 | 9..10 (lb 9 + wt-10 witness) | 10 | - | 162/25 (d=9), 8 (d=10) | - |
| Dihedral QT D_6 | 54 | 11 | 4 exact | 6 | 4 | 88/27 | rate win, d capped |
| Dihedral QT D_8 | 72 | 13 | 4 exact | 6 | 4 | 26/9 | k=13 > 12 at n=72, w=6, but d=4 < 6 |

Direct wins at matched `n = 72`: the symmetric `W = I_6` `B_73` bivariate-bicycle code over `Z_2 x Z_3` hits exact `[[72, 8, 8, 8]]` (`w = 9`, BPT `= 64/9 = 7.11 > 6`), a +33% minimum-distance and +18.5% BPT improvement over the IBM `[[72, 12, 6]]` baseline at identical block length. `B_73` over `Z_3 x Z_3` hits exact `[[108, 16, 7, 7]]` (BPT `= 196/27 = 7.26`), beating IBM on `k`, `d`, and BPT. `B_61` hits exact `[[60, 2, 8, 8]]`. Ramanujan `Paley(5)` scales cleanly `[[40,8,4,4]] -> [[60,8,6,6]] -> [[80,8,8,8]]` (BPT `= 32/5 = 6.4 > 6`) `-> [[100, 8, d in [9, 10]]]` (certified `d >= 9` plus weight-10 witness).

Honest gaps vs IBM (reported, not hidden): IBM retains strictly lower check weight (`w = 6` vs `9..10` for the Brandt and Paley codes), larger 4-cycle-free Tanner girth (`6` vs `4`), and the peak `w = 6` BPT (`80/9 = 8.89` on `[[90, 8, 10]]`). The dihedral Quantum Tanner codes keep `w = 6` and beat IBM on rate at `n = 72` (`D_8`: `k = 13 > 12`; `D_6 [[54, 11, 4, 4]]`), but their local `[3,2,2]` code caps `d_loc = 2`, limiting `d = 4 < 6`.

## Pillar 3: Exact F_2-Eigenvector Lifted-Product Distance Obstruction Theorem

Any weight-`w_0` simultaneous `F_2`-eigenvector `u` of the base blocks `(M_r, N_s)` produces a constant-weight `ker(H_Z)` vector `v_u` independent of lift order `m`. An overlapping dual eigenvector `w` with `u . w = 1 (mod 2)` (as in the Barbell clique twins `{2,3,4}`) yields `z_w in ker(H_X)` with `v_u . z_w = 1`, proving `d <= 4` (shift 1) and `d <= 6` (shift 2) for **all** lift orders `m >= 2`. This explains the isolated `B_61` twin `e_2 + e_4`: trivial (inside `rowspace(H_X)`) for `m = 5..7`, escaping to a weight-6 logical operator at `m = 8`. Twin-free bases (`Paley(5)`, `Paley(13)`, and `B_73` with zero weight-2 joint eigenvectors) have no such obstruction and climb past `d = 8`.

## Negative-Control Traps (all 8 caught)

| Trap | What it proves |
|---|---|
| T01 | Non-`1 mod 12` primes all fail `W = I_h` and strict symmetry; all `1 mod 12` primes pass (theorem is iff, not one-directional) |
| T02 | `B_73` has no cubic factor and zero collision on `D_K = 148` / `D_K = 257` (ell=2 factor degrees `[1,2,2]`, quadratic discs `[5, 13]`) |
| T03 | A broken IBM BB pair with nonzero orthogonality entries (48) fails CSS, so the baseline commutation is necessary |
| T04 | Barbell twin dual overlap caps distance at `d <= 4` / `d <= 6` for every tested `m in {2,3,4,5,6,8,10}` |
| T05 | `B_61` isolated twin stays trivial for `m = 5..7` and becomes logical exactly at `m = 8` |
| T06 | Quantum Tanner local `d_loc = 2` caps `d = 4` (`D_6`: `k=11`, `D_8`: `k=13`) |
| T07 | Girth-4 vs girth-6 honest tradeoff is detected and reported (`B_73`/`Paley(5)` girth 4 vs IBM girth 6) |
| T08 | Perturbed 2D Sylvester spectra (single-axis and double-corner violations) are caught by the joint certificate |

## Reproduction (3-mode parity)

Run from the repository root with Python 3.10 or later:

```sh
python3 -I -B studies/b73_wi6_hecke_qldpc_vs_ibm_bb/verify_b73_wi6_hecke_tanner_vs_ibm_bb_qldpc.py
python3 -I -O -B studies/b73_wi6_hecke_qldpc_vs_ibm_bb/verify_b73_wi6_hecke_tanner_vs_ibm_bb_qldpc.py
python3 -I -B -W error studies/b73_wi6_hecke_qldpc_vs_ibm_bb/verify_b73_wi6_hecke_tanner_vs_ibm_bb_qldpc.py
```

All three modes exit 0, produce zero bytes on stderr, and produce byte-identical stdout (66 bytes):

```text
SUMMARY: core=10/10 traps=8/8 all_passed=True sha256=bf9ec6b77c03
```

Stdout SHA-256: `3a2c26dc8bdc4e8d1eec296750ba0c6d8f6536f90c68a70d4772bcb68dad4ec2`. The verifier also writes the canonical `results.json` next to itself (SHA-256 `bf9ec6b77c03c90d5bffd83fba5a301c7d6c4255db08a403b66e0484e8f376ea`); pass `--out <path>` to redirect it.
