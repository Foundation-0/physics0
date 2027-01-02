# Central-Factor w=6 Girth=6 Brandt Lifted-Product CSS Codes vs IBM Bivariate-Bicycle Baselines, and From-Scratch B_{97,inf} (W = I_8)

**Verdict:** `VERIFIED_EXACT_Q_F2` (`10/10` core checks PASS, `8/8` adversarial traps CAUGHT, pure `int`/`Fraction`/`F_2`, `0` floats, `0` raw `/` division, `0` bare asserts, `0` hardcoded Brandt matrices, 3-mode byte-identical output).

Run the suite from this directory on POSIX with Python 3.10 or later:

```sh
python3 -I -B verify_central_brandt_w6_girth6_qldpc_b97.py
python3 -I -O -B verify_central_brandt_w6_girth6_qldpc_b97.py
python3 -I -B -W error verify_central_brandt_w6_girth6_qldpc_b97.py
```

All three modes exit `0` with byte-identical output (`10/10 PASS`, `8/8 TRAPS`) and regenerate `results.json`.

## Key Exact Findings

1. **Central-Factor `w = 6, girth = 6` Brandt Lifted-Product CSS Codes vs IBM BB (`C05`-`C08`, `C10`, `T05`-`T06`):**
   - Lifting integral 3-regular symmetric Brandt graphs `B_p(2)` (`p == 1 mod 12` gives `W = I_h`) with free transpose-symmetric group shifts paired with central `A_2 = I_h x (g_1 + g_2 + g_3)` enforces `A_1 A_2 = A_2 A_1` automatically (`CSS = 0`), exact `w_X = w_Z = 6`, exact `P A_i P = A_i^T` duality (`d_X = d_Z`), and exact 4-cycle-free `girth_X = girth_Z = 6` across all six certified codes (`B_37`, `B_61`, `B_73`, `B_97`).
   - **Matched `n = 72, w = 6, girth = 6` Distance Win:** `B_37` over `Z_3 x Z_4` achieves **100% exact `[[72, 4, 8, 8]]`** (`BPT = 32/9`), beating IBM `[[72, 12, 6, 6]]` (`BPT = 6`) on distance (`d = 8 > 6`, `+33%`) with zero check-weight or girth penalty. `B_37` over `Z_3 x Z_5` hits `[[90, 4, d in [9, 10]]]` (exact lower bound `>= 9` plus weight-10 witness, `w = 6, girth = 6`), and `B_37` over `Z_3 x Z_8` hits `[[144, 4, d in [7, 12]]]` (`w = 6, girth = 6`). Higher-genus `B_61` (`n = 150`), `B_73` (`n = 144`), and `B_97` (`n = 192`) all hit `k = 8, w = 6, girth = 6, d_ub = 8`.
   - **Central-Factor Scalar Ceiling & Honest Gaps vs IBM BB:** Any codeword `c in ker(A_2^T)` gives a single-block logical candidate `(e_i x c) || 0` capping `d_X <= d_cl(ker A_2^T)` (`6` on `Z_2 x Z_6`, `8` on `Z_3 x Z_4`, `10` on `Z_3 x Z_5`, `12` on `Z_4 x Z_6`, `16` on `Z_3 x Z_8`), explicitly realized on `B_73 (n=144)` and `B_97 (n=192)` (`T06`). Because `m = n / (2h)` shrinks by `1/h` versus IBM `h = 1`, IBM retains higher `k` and peak `w = 6, girth = 6` BPT (`6`, `80/9`, `12` at `n = 72, 90, 144`) whereas the central `B_37` `[[72,4,8,8]]` sits at `BPT = 32/9`. Non-central `B_73` at `w = 9, girth = 4` (`[[72, 8, 8, 8]]`, `BPT = 64/9`) beats IBM `[[72, 12, 6]]` in both `d` and BPT.

2. **From-Scratch `B_{97,inf}` (`W = I_8`) & Five-Prime `p == 1 (mod 12)` Atlas (`C01`-`C03`, `T07`-`T08`):**
   - `B_{97,inf} = (-7, -97 / Q)` (`disc = 9409, h = 8, units = [2]*8, mass = 4, W = I_8`) splits via `B(97)` into **`97a`** (`3D`, `W = +1`, `D_K = 49 = 7^2`, **cyclic `C_3` field `Q(zeta_7)^+ = Q(2 cos(2pi/7))`** via `y = x + 1` giving `y^3 + y^2 - 2y - 1`) + **`97b`** (`4D`, `W = -1`, **prime discriminant `D_K = 2777`**, full `S_4` Galois group proved by Dedekind Frobenius witnessing cycle types `(4), (1,3), (1,1,2), (2,2)` eliminating `C_4, V_4, D_4, A_4`). Certified by `Q`-Sturm, Joint 2D Sylvester-Hankel `(7, 0, 0, 1)`, and `deg 14` palindromic `Z[u]` Ihara-Bass RH.

3. **Exact 3-Clause Algebraic `girth >= 6` Characterization (`C04`, `C09`, `T01`-`T04`):**
   - `girth(H_X) >= 6` holds iff (A) `A_1` has distinct row-pair shift diffs, (B) `A_2` is a Sidon 3-set in `G` (`|G| >= 7`), and (C) multi-edge shift diffs of `A_1` avoid `Delta(A_2)` (`|G| >= 8` for every multi-edge Brandt `B_p(2)`). Verified exact against BFS girth under all three isolated single-clause collapses (`6 -> 4`) and exhaustive `Z_6 / Z_7` impossibility.

## Honest Trade-Offs

- **Distance win at matched parameters:** `B_37` `[[72, 4, 8, 8]]` beats IBM `[[72, 12, 6]]` on distance (`8 vs 6`, `+33%`) at exact matched `n = 72, w = 6, girth = 6`.
- **Rate and BPT gap:** IBM keeps higher `k` (`12 vs 4` at `n = 72`) and higher peak BPT (`6`, `80/9`, `12` vs central `32/9` at `n = 72`) because the central-factor construction pays a `1/h` block-size penalty.
- **Scalar ceiling:** the central single-block ceiling `d_X <= d_cl(ker A_2^T)` caps `B_73` and `B_97` at `d <= 8` on `Z_3 x Z_4`.
- **Non-central escape:** dropping the central constraint, `B_73` at `w = 9` reaches `[[72, 8, 8, 8]]` (`BPT = 64/9`), beating IBM on both `d` and BPT at the cost of `girth = 4` and higher check weight.

## Forward Directions

- **Non-central girth-6 commuting Brandt-Hecke lifts:** break the central `I_h` scalar distance ceiling at `w = 6, girth = 6` by constructing non-central commuting 3-term lifted pairs `(A_1, A_2)` to push `k >= 12` and BPT above `6..12`.
- **GPU BP+OSD decoding** of girth-6 `B_37 [[72, 4, 8, 8]]` vs IBM `[[72, 12, 6]]` to quantify the real error-floor gain of `girth = 6` over `girth = 4`.
- **Next `W = I_h` prime `B_{109,inf}`** (`h = 9`) and Gross-Waldspurger discriminant twists on `B_97` to separate `97a` (`C_3` cubic `D_K = 49`) from `97b` (`S_4` prime quartic `D_K = 2777`).
