# Exact BPT=32 / BPT=26 qLDPC, w=6 Eichler [[288,12,18]], Odd-q Baer-Sum, and Dedekind / Wreath Galois Suite

Pure-stdlib exact-arithmetic discovery package. All computation uses Python
`int` / `Fraction` / bit-packed F_2: zero floats, zero external dependencies,
fully deterministic.

## Files

- `verify_bpt32_eichler288_q3_q7_baer_dedekind_wreath.py` - the verification suite (single file, stdlib only).
- `results.json` - certified output payload: 10/10 checks PASS, 9/9 adversarial traps PASS.
- `SHA256SUMS.txt` - SHA256 digests of the files in this directory.

## Certified results (C01 - C10, all PASS)

- **C01 (abelian BPT = 32 > 30):** `Z_16 x Z_4 x Z_2` gives `[[256, 32, 16]]` (row weight w = 8, girth g = 6, ranks [112, 112], entrywise H_X <-> H_Z isometry). A 4-step central Z_2 lifting (orbit counts 277 -> 11911 -> 51119 -> 331 -> 14) proves 0 non-stabilizer logicals of weight <= 15 plus weight-16 witnesses, so exact d_X = d_Z = 16 and exact BPT = 32.
- **C02 (non-abelian 2BGA BPT = 26 > 25):** `D_4 x Z_16` gives `[[256, 26, 16]]` (left-right 2BGA, w = 8, g = 6, ranks [115, 115]). The nontransitive Tanner check-triangle profile partition has sizes [32, 32, 64], which excludes abelian-BB presentations. Independent 4-step X and Z liftings (orbit counts 547 -> 23193 -> 12727 -> 205 -> 14 each) prove exact d_X = d_Z = 16 and exact BPT = 26.
- **C03 (low-degree w = 6 Eichler-order code):** Eichler order O(13, 3) lifted by Z_6 x Z_6 gives `[[288, 12, 18]]` (w = 6, column weight 3, g = 6, ranks [138, 138], order-72 W_13 x Z_6 x Z_6 CSS symmetry, exact BPT = 27/2). An exact 4-orbit branch-and-bound (24,010,297 X nodes / 27,939,063 Z nodes) excludes all weights <= 16 and, with verified weight-18 X and Z logical witnesses, proves d_X = d_Z = 18.
- **C04 (q = 3 census, 100 levels p <= 4500):** 100/100 Gorenstein (socle dimension 1 over F_3); 98/100 exact 1x on Mazur-good primes; only p = 307 (3x, ell = 53) and p = 2089 (9x, ell = 59) overshoot.
- **C05 (p = 2089 Baer-sum S_4-triple and dichotomy):** dim W^- = 97 with 8 F_3-rational blocks (socle dimension 1 each, generator dims [2, 1, 4, 1, 2, 2, 1, 2]), two chi_{-3} twist pairs, and two mod-3 congruent disc-2089 elliptic curves realizing block D. The Baer-sum triple (C, D, B) over Q(sqrt(-3), 2089^(1/3)) forces odd zero parity: 49/49 primes with ell == 2 (mod 3) give v_3 >= 3 (9x), 36/36 inert primes are zero-free, and 0/9 split primes give a single zero. Live verified valuations: v_3(T_3 - 4) = 10, v_3(T_59 - 60) = 3, unrestricted ell = 163 == 1 (mod 3) drops to v_3 = 2 (3x), and (T_5 - 6) + (T_2 - 3) hits v_3 = 1 (1x). The 4-dimensional mod-2 dihedral module matches 10/10 primes.
- **C06 (first q = 7 census, 45 levels p <= 2000):** 45/45 Gorenstein, 45/45 Mazur bad-prime law (0 violations), 45/45 exact 1x (0 overshoots).
- **C07 (T_2-monogenicity ceiling, 10-digit obstruction, p = 101 tower):** zero direct T_2-monogenic factors in degree 15 or 17..22 across W = +1 (p <= 1050) and W = -1 (p <= 600); all four sub-300 survivors (523, 631, 701, 743) are obstructed by larger primes. Pocklington-certified 10-digit index prime 5346999503 at p = 971 (S_26). Exact p = 101 lattice tower 64 | 448 | 896.
- **C08 (Dedekind essential discriminant divisor 2 | i(K)):** exact Round-2 maximal order plus Berlekamp splitting certifies p = 761, W = +1 (S_20): index 9092, 36-digit squarefree Pocklington-certified disc(O_K), O_K/2O_K residue degrees [2, 2, 7, 9], so n_2 = 2 > 1 gives 2 | i(K) and unconditional non-monogenicity. Also p = 557 (S_18): index 6291, 32-digit squarefree disc(O_K) (recursive Pocklington on a 28-digit factor), O_K/3O_K degrees [2, 6, 10].
- **C09 (algebraic wreath proofs):** p = 571 (C_2 wr C_3): exact 5x5 Sylvester resultant with disc(g_3) = 56^2 plus Frobenius cycle types. p = 389 (S_3 wr C_2): exact identity 4 f_6 = (2x^3 + 3x^2 - 3x - 1)^2 - 5(x^2 + x - 1)^2 with disc = 5^3 * 3881. Ferrari cubic resolvents (D = 5, non-square disc = 725) for all five D_4 quartics (p = 137, 173, 199, 311, 431).
- **C10 (non-wreath primitive non-existence, scanned window):** all 232 irreducible factors of degree 4 <= d <= 32 inside the tested dimension window split into 223 full S_d factors plus 9 certified imprimitive wreath factors, with 0 non-wreath primitive proper subgroups. See "Scope clarifications" below for the exact window; this is not a claim about all spaces with p <= 1200.

## Adversarial traps (T01 - T09, all PASS)

- **T01:** abelian BPT-32 shift perturbation collapses to k = 12, d <= 12.
- **T02:** non-abelian left-left CSS commutation break: 1024 non-commuting pairs.
- **T03:** O(13,3) shift perturbation drops to k = 8, d <= 14.
- **T04:** the all-primes 9x claim is falsified at p = 2089, ell = 163 (v_3 = 2).
- **T05:** q = 7 Mazur bad-prime trap at p = 29, ell = 17 gives v_7 = 2.
- **T06:** bounded-prime trap: p = 971 passes all q < 300 but fails the 10-digit prime 5346999503.
- **T07:** p = 101 Fricke-minus-only index trap: 64 vs the full indices 448 / 896.
- **T08:** naive dim ker(F - I) = g trap at p = 523: g = 3 but true residue degrees are [1, 4, 10].
- **T09:** perturbed p = 571 cubic subfield trap: disc(g_3) = 3221 (non-square) and Sylvester value -3 != 8.

## Decoder handoff: exact `gpu_handoff_codes` contents in `results.json`

Three codes are exported with complete H_X / H_Z row supports and minimal-weight
logical witnesses:

- `Z16xZ4xZ2_256_32_16`: params [256, 32, 16], w = 8, g = 6, gs = [0, 21, 105, 123], hs = [0, 78, 113, 124]; 128 hx_rows and 128 hz_rows, every row of weight 8; x_logical_wt16 = [0, 13, 17, 95, 133, 138, 144, 145, 164, 200, 218, 225, 236, 244, 248, 254]; z_logical_wt16 = [0, 10, 18, 31, 36, 54, 58, 79, 84, 102, 110, 123, 143, 147, 158, 193].
- `D4xZ16_256_26_16`: params [256, 26, 16], w = 8, g = 6, gs = [0, 29, 87, 114], hs = [0, 31, 86, 93]; 128 hx_rows and 128 hz_rows, every row of weight 8; x_logical_wt16 = [7, 15, 48, 49, 56, 57, 96, 104, 128, 136, 150, 158, 163, 171, 199, 207]; z_logical_wt16 = [19, 27, 38, 46, 68, 76, 97, 105, 149, 157, 166, 174, 224, 231, 232, 239].
- `O13_3_Z6xZ6_288_12_18`: params [288, 12, 18], w = 6, g = 6; 144 hx_rows and 144 hz_rows, every row of weight 6; x_logical_wt18 = [6, 7, 8, 9, 10, 11, 19, 21, 23, 30, 32, 34, 126, 128, 130, 138, 140, 142]; z_logical_wt18 = [181, 183, 185, 192, 194, 196, 204, 205, 206, 207, 208, 209, 217, 219, 221, 229, 231, 233].

The complete row supports (every `hx_rows` / `hz_rows` entry) are stored in
`results.json` under `gpu_handoff_codes`.

## Reproduction (3 modes, byte-identical output)

Run from inside this directory:

    python3 -I -B verify_bpt32_eichler288_q3_q7_baer_dedekind_wreath.py
    python3 -I -O -B verify_bpt32_eichler288_q3_q7_baer_dedekind_wreath.py
    python3 -I -B -W error verify_bpt32_eichler288_q3_q7_baer_dedekind_wreath.py

Each mode rewrites `results.json` next to the script. All three modes exit 0
with empty stderr and produce a byte-identical `results.json` (sha256
ca853588cbb397bb2ca2959c6ecb207a9524b5d8205a67f073e4679db58d07e6, payload_sha256
3f39d8a79a0fff23b03271d61099e8f06e207658fa86deb2dd8d1da9e8206e68). Runtime is
roughly 572-574 seconds per mode.

## Scope clarifications

- **C10 window:** the census covers all 232 irreducible factors inside the
  tested dimension window: W = +1 with d_tot <= 32, and W = -1 through
  p <= 720 with d_tot <= 32. Spaces with d_tot > 32 (starting at p = 853 for
  W = +1 and at p = 599 for W = -1) and all W = -1 spaces with p > 720 (such as
  p = 733, W = -1) are outside the scanned window. No claim is made that zero
  spaces were skipped for all p <= 1200.
- **C05 valuation:** the live verified value is v_3(T_3 - 4) = 10 (recorded in
  `results.json` as the first entry of `v_3_at_ell3_ell59_ell163_comb`,
  whose full value is [10, 3, 2, 1]).
- **C02 profile:** the check-triangle profile sizes [32, 32, 64] are the
  nontransitive Tanner check-triangle partition sizes recorded in `results.json`
  as `check_tri_profile_partition`; no orbit key is claimed.

## SHA256 digests

- `verify_bpt32_eichler288_q3_q7_baer_dedekind_wreath.py`:
  492dd9ad69a3cd98869ced44effaac82ea3730f26ea9ed4ff5897b12df5b2b2e
- `results.json`:
  ca853588cbb397bb2ca2959c6ecb207a9524b5d8205a67f073e4679db58d07e6
- `README.md`: see `SHA256SUMS.txt`.
