# BPT-36 Non-Abelian and w=6 Cyclotomic qLDPC, q=3/5 Eisenstein Non-DVR, and Primitive Hecke Galois Suite

Exact, reproducible verification artifacts for ten certified results (C01-C10) plus ten adversarial traps. All arithmetic is pure stdlib `int`/`Fraction`/`F_2`; no floats anywhere in the verifier.

## Contents

- `verify_bpt36_q8_w6_q3_p9000_nondvr_f20_f42_cid3.py`: the verifier (4281 lines, sha256 `257b3ae06e6b`, AST clean).
- `results.json`: full machine-readable results (sha256 `20ead458d127`).
- `DISCOVERY_MAP.md`: per-result discovery map with all certified parameters.

## Verified results

### Non-abelian BPT = 36 > 32

`Q_8 x Z_4 x Z_4 [[256, 36, 16]]` (left-right 2BGA, `w = 8`, `col_wt = 4`, `g = (6, 6)`, `rk = 110`, `|Z| = 32`). An exact 5-stage central `Z_2` lifting proves zero nontrivial logicals of weight `<= 15` together with explicit weight-16 witnesses, and the joint X-Z overlap partition `[64, 64]` excludes all abelian 2BGA/BB presentations despite uniform `[128]` single-side profiles.

### Weight-6 cyclotomic and Mersenne frontiers (BPT > 27/2)

- `Z_85 x Z_2 (= Z_170) [[340, 16, 18]]` with `BPT = 1296/85`: exact pair-map branch-and-bound at `max_w = 16` (13,635,379 nodes, 0 collisions) plus weight-18 witnesses prove exact `d_X = d_Z = 18`.
- `Z_127 [[254, 14, 16]]` with `BPT = 1792/127` (`127 = 2^7 - 1`): exact pair-map branch-and-bound at `max_w = 14` (1,528,698 nodes, 0 collisions) plus weight-16 witnesses prove exact `d_X = d_Z = 16`.
- Five additional connected CSS handoff codes with verified ranks, girths, and Z/X witnesses, exported explicitly as `upper_bound_only`: `Z16xZ12`, `D6xZ16` (girth 8), `Z32xZ4xZ2`, `Z40xZ4`, `D4xZ6xZ4`.

### Eisenstein q = 3, 5, 7, 11, 13 dissection

- `q = 3`: first `27x` overshoot at `p = 7057` (0 dihedral blocks, cure `(T_5 - 6) + (T_7 - 8)`), first `q^2 | m_p` `9x` at `p = 7669` (cure `(T_3 - 4) + 2(T_5 - 6)`), and delayed uniformizer `p = 8731` (`ell = 113`).
- `q^2 | num((p-1)/12)` Gorenstein non-DVR census: all `44/44` checked levels have `soc = 1`. For `q = 3` (p <= 2500): 10 non-DVRs vs 10 DVRs. First `q = 5` non-DVRs: `401, 701, 751, 2351` vs 14 DVRs. `q = 7`: `6/6` DVRs. `q = 11, 13`: `23/23` and `20/20` with exact `1x`.

### Primitive non-S_d weight-2 Hecke Galois groups

- First: `F_20 = AGL_1(F_5)` at `47^2 = 2209` (`D_5(T_2, 2) - 9`, `disc = 5^5 * 47^2`).
- Second: `F_42 = AGL_1(F_7)` at `71^2 = 5041` (`D_7(T_2, 2) + 21`, `disc = 7^7 * 71^3`).
- Complete 241-factor `11 <= p <= 1200` non-CM dichotomy: 231 full `S_d` + 9 imprimitive wreaths + 1 `C_4` at `p = 1069+` + 0 proper primitive non-`S_d`; plus `p = 1229+ D_4`, `p = 1667+ S_57`, and composite `N = 121 C_4` / `N = 169 V_4`.

### First prime-level 3 | i(K) Hecke field

`p = 859 W = +1` (`S_29`): Round-2 `idx_3 = 729`, `O_K / 3O_K` degrees `[2, 2, 2, 2, 13]`, `n_2(3) = 4 > N_3(2) = 3`. All six prime-level `2 | i(K)` fields are also certified: `347-, 401-, 499-, 577+, 761+, 887+`.

## Reproduction

```
python3 -I -B verify_bpt36_q8_w6_q3_p9000_nondvr_f20_f42_cid3.py
python3 -I -O -B verify_bpt36_q8_w6_q3_p9000_nondvr_f20_f42_cid3.py
python3 -I -B -W error verify_bpt36_q8_w6_q3_p9000_nondvr_f20_f42_cid3.py
```

All three modes produce byte-identical output (sha `20ead458d127`) with `0 B` stderr, `10/10` checks PASS, and `10/10` adversarial traps PASS.
