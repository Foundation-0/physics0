# Fixed-point-free Eichler-Brandt qLDPC codes and exact 97a/109b twist splitting

This study certifies, in exact rational and finite-field arithmetic, a
fixed-point-free (FPF) Eichler-Brandt construction of quantum LDPC codes that
strictly beats several IBM and 2BGA benchmarks at matched weight `w = 6` and
girth `6`, together with an exact double-sided pure-prime twist separation
between the modular curves `97a` and `109b` and an Atkin-Lehner splitting of
`S_2(Gamma_0(157))^-`.

Scope: every claim below is checked by the committed verifier
`verify_siege_ibm90_ibm144_fpf_w_qldpc_97a_109b.py` (pure Python standard
library, exact `int`/`Fraction`/bit-packed `F_2` arithmetic, zero floats, zero
bare `assert` statements, zero hardcoded Brandt matrices). `results.json` is
generated fresh by running that verifier in this directory. Nothing here is a
numerical or heuristic claim; distance bounds marked `d_ub` are upper bounds
only, and the gap section below states what is not yet beaten.

## Replay

Run from this directory with Python 3.10 or later:

```sh
python3 -I -B verify_siege_ibm90_ibm144_fpf_w_qldpc_97a_109b.py
python3 -I -O -B verify_siege_ibm90_ibm144_fpf_w_qldpc_97a_109b.py
python3 -I -B -W error verify_siege_ibm90_ibm144_fpf_w_qldpc_97a_109b.py
```

All three modes exit 0 with empty stderr and byte-identical stdout
(SHA256 `6d97ac345e5133169ea60ef949e60d63d2f1f2a16c5ecb1d42f74a0cd5a626a0`).
Each run rewrites `results.json`
(SHA256 `e04ac50143d7f33a5e27cd32ff06127f32fe00a4c23552d1b6f37f1c0c1c26c6`).
Result: 10/10 core checks PASS, 8/8 adversarial traps PASS.

## Pillar 1A: three-matrix distinction and prime-level obstruction (C01-C02, T01-T02)

The verifier separates three distinct operators that are often conflated:
the automorphism-weight symmetrizer `W_wt`, the ramified Atkin-Lehner
involution `U_p = B_p(p)`, and modular-symbol conjugation `eps`. Across 15
primes (live quaternion BFS for `11..109` plus live Manin symbols at `157`),
`Tr(U_p) >= 1` always holds, which forces a fixed ideal class and obstructs
fixed-point-free constructions at prime level.

That obstruction is shattered by from-scratch squarefree Eichler-Brandt orders
in `B_{13,inf}`, which inherit `W_wt = I_{q+1}` and achieve `Tr(W_13) = 0`
whenever `(-13/q) = -1`:

- `O(13,3)`: `N = 39`, `h = 4`, `Tr(W_13) = Tr(W_3) = 0`.
- `O(13,5)`: `N = 65`, `h = 6`, loop-free, `Tr(W_13) = 0`, with commuting
  Klein-4 group `{I, W_13, W_5, W_65}`.
- Control `O(13,7)`: `Tr(W_13) = Tr(W_7) = 2` (obstruction intact).

The verifier also certifies `|G| >= 9` is necessary for central girth-6
repeated edges: 0 valid configurations on order-8 groups versus 36 on `Z_9`.

## Pillar 1B: breakthrough `O(13,3)` FPF `[[120, 8, 12, 12]]` (C03, T03-T05)

Lifting `O(13,3)` over `Z_3 x Z_5` yields a connected CSS code at exact
`w = 6`, `girth = 6` with 100% exact `d_X = d_Z = 12`, certified by a
`Z_3 x Z_5`-symmetry-reduced exact block solver that exhausts all weights
`<= 11` plus explicit weight-12 logical witnesses. `BPT = 48/5 = 9.60`,
strictly beating:

| Code | BPT | Margin |
|---|---|---|
| IBM `[[72, 12, 6]]` | 6 | +60% |
| `B_37 W_37` `[[72, 8, 8]]` | 64/9 | +35% |
| IBM `[[108, 8, 10]]` | 200/27 | +29.6% |
| IBM `[[90, 8, 10]]` | 80/9 | +8.0% |
| 2BGA `Z_10 x Z_6` `[[120, 8, 10]]` (matched `n = 120`) | 20/3 | +44% |
| 2BGA `A_4 x Z_5` `[[120, 8, 8]]` (matched `n = 120`) | 64/15 | +125% |

## Pillar 1C: matched `n = 90, 108, 144` and honest gaps (C04-C05)

- Exact `[[90, 8, 10, 10]]` with `BPT = 80/9`, matching IBM `[[90, 8, 10]]`;
  odd `|G| = 15` semisimplicity blocks the `B_37` `k`-doubling trick there.
- `[[144, 12, d_ub = 12]]` matching the Gross code's `BPT = 12`.

Honest gaps: IBM Gross `[[144, 12, 12]]` remains unbeaten at matched
`n = 144`, `w = 6`, `girth = 6`. The `n = 144` distance is an upper bound
(`d_ub = 12`), not an exact distance, and `O(13,3)` FPF plateaus at `d <= 12`
for `n = 144` (its sweet spot is `n = 120`).

## Pillar 2A: `97a` vs `109b` double-sided prime twist split (C06-C08, T06-T07)

- Independent exact-`Q` Manin `S_2(109)^-` matches `B_109(2)` and `W_109`
  (`Tr = -2`).
- Across all 605 split fundamental discriminants `D` in `(-4000, 0)`, `109b`
  (`C_3`, `Q(zeta_7)^+`) has exactly 4 non-parity vanishing twists
  `{-1844, -1959, -2099, -2207}`, establishing two-sided pure-prime
  splitting: `D = -727` vanishes on `97a` only, while `D = -2099, -2207`
  vanish on `109b` only.
- On `109c` (`S_4`, `D_K = 7537`), 4 pure-prime inert twists
  (`D = -199, -367, -419, -1423`) achieve analytic rank `>= 8`.

## Pillar 2B: `S_2(Gamma_0(157))^-` (C09-C10, T08)

`W_157` (`Tr = -2`) splits `S_2(157)^-` into an irreducible 5-dimensional
factor (mod 2) plus a 7-dimensional factor (mod 3), proving zero `C_3`
(`D_K = 49, 81`) recurrence. An exact `Q`-Sturm Ramanujan bound certifies
12/12 roots inside the window (`7.997584 < 8`). The display curve `73a2` is
noted as 2-isogenous to `73a1`.

## Files

| File | Purpose |
|---|---|
| `verify_siege_ibm90_ibm144_fpf_w_qldpc_97a_109b.py` | Exact-Q verifier (10 checks, 8 traps) |
| `results.json` | Fresh output of the verifier, byte-identical across replay modes |
| `README.md` | This file |
