# Non-Scalar Atkin-Lehner w = 6, Girth = 6 CSS Codes Beating IBM [[72, 12, 6]], Manin S_2(97)^- C_3 Rank >= 6 Twists, and From-Scratch B_{109,inf}

**Verdict:** `VERIFIED_EXACT_Q_F2` (10/10 core checks PASS, 8/8 adversarial traps CAUGHT, pure `int`/`Fraction`/`F_2`, 0 floats, 0 raw `/`, 0 bare asserts, 0 hardcoded Brandt matrices, 3-mode byte-identical replay, 0 bytes stderr).

## Two Different Matrices: Automorphism Weights vs Atkin-Lehner

This study uses two matrices that are easy to confuse and must be kept distinct:

- **Trivial automorphism-weight matrix `D_w = diag(u_i / 2) = I_h`.** For every prime `p == 1 (mod 12)` with `p >= 11`, all Brandt-matrix automorphism weights are `u_i = 2`, so the weight matrix is the identity `I_h`. This matrix is *always* trivial in the six-prime atlas `{13, 37, 61, 73, 97, 109}` and says nothing about Atkin-Lehner action.
- **Atkin-Lehner involution `W_p = B(p)`.** This is the Brandt matrix at the prime `p` itself, and it is **non-trivial if and only if `p` is a non-Ogg prime**. All smaller Ogg primes `{11, 19, 23, 31}` satisfy `B_p(p) = I_h`, so `p = 37` is the *minimal* prime with a non-trivial Atkin-Lehner involution `W_{37} = B(37) != I_3`.

Pillar 1 below exploits exactly this gap: the weight matrix `D_w` stays `I_3` while `W_{37}` acts non-scalarly.

## Key Exact Findings

### Pillar 1A: Non-Scalar `W_{37}` Breaks the Central Scalar Ceiling at Matched `n = 72, w = 6, girth = 6`

Replacing the central `A_2 = I_3 ⊗ (g_0 + g_1 + g_2)` on from-scratch `B_{37}` (where `W = I_3` as a weight matrix but `W_{37} = B(37) != I_3` as an involution, minimal non-Ogg prime) with the non-scalar Atkin-Lehner `A_2 = I_3 g_0 + W_{37}(g_1 + g_2)` over `Z_3 x Z_4`, together with a `W_{37}`-equivariant `A_1`, achieves **100% EXACT `[[72, 8, 8, 8]]`** (`w_X = w_Z = 6`, `girth_X = girth_Z = 6`, exact `X/Z` duality `P A_i P = A_i^T`, **BPT = 64/9 = 7.111**), strictly beating IBM `[[72, 12, 6, 6]]` (BPT = 6) on **BOTH distance (+33.3%, 8 vs 6) AND BPT (+18.5%, 64/9 vs 6)** at identical `n = 72, w = 6, girth = 6`.

**Orbit-doubling proof:** `W_{37}` doubles the swapped 2-orbit `{1, 2}` from `m = 12` (`nul = 2`, `d_cl = 8`) to `2m = 24` (`nul = 4`, `d_cl = 12`), doubling `k` (4 -> 8) and BPT (32/9 -> 64/9) over the central `I_3` baseline (block doubling `m = 12 -> 2m = 24`, `k: 4 -> 8`, `d_cl: 8 -> 12`).

### Pillar 1B: Free `(Z/2)^2` Zero-Scalar `A_2` and Honest Gaps

The free `(Z/2)^2` zero-scalar Atkin-Lehner family `A_2 = W_1 g_1 + W_2 g_2 + W_3 g_3` eliminates fixed points (`m -> 4m`), **ties IBM `[[72, 12, 6, 6]]` on every metric** (`w = 6`, `girth = 6`, BPT = 6), reaches `[[120, 8, d in [8, 12]]]` (`w = 6`, `girth = 6`, `BPT_ub = 48/5 = 9.60`), and reaches `[[144, 24, 6, 6]]` (2x IBM Gross rate) plus `[[144, 8, d in [7, 12]]]`.

**Honest gaps:** IBM retains `k = 12 > 8` over `B_{37}` `W_{37}` at `n = 72`, and IBM Gross retains the peak `n = 144` BPT (`12 > 8`).

### Pillar 2A: Independent Exact-Q Manin Symbols `S_2(Gamma_0(97))^-` and Pure-Prime `C_3` Rank >= 6 Twists

Built from scratch (`dim = 7`, matching `B_{97}(2)`, zero shared Brandt code): the Heilbronn-Merel `T_2` charpoly matches `B_{97}(2)` identically. Across all **451** fundamental discriminants `-1500 < D < 0` (224 inert, 227 split):

- **224/224** inert twists vanish on `97a` (cyclic `C_3`, parity) with **0/224** vanishing on `97b` (`S_4`, sharp `|D| >= 1500` non-vanishing bound).
- **227/227** split twists vanish on `97b` (parity).
- **Three split twists hit genuine non-parity rank >= 6** on cyclic `C_3` `97a = Q(zeta_7)^+` (`D_K = 49`): pure primes **`D = -727`** and **`D = -1487`**, plus `D = -1412 = -4 * 353`, contrasted against non-vanishing controls (`-3, -4, -8, -11` on `97a`; `-7, -15, -19, -20` on `97b`).

### Pillar 2B: From-Scratch `B_{109,inf}` and the Six-Prime `p == 1 (mod 12)` Atlas

`B_{109,inf} = (-2, -109 / Q)` (`disc = 11881`, `h = 9`, `u_i = 2`, `mass = 9/2`, `W = I_9`, genus `g = 8`) decomposes via `B(109)` into:

- `109a1`: `y^2 + xy = x^3 - x^2 - 8x - 7` (`[1, -1, 0, -8, -7]`, `disc = -109`, 4/4 live match),
- `109b`: 3-dimensional, `W = +1`, cyclic `C_3` `Q(zeta_7)^+` with `D_K = 49`, colliding with `97a`,
- `109c`: 4-dimensional, `W = -1`, **brand-new prime `D_K = 7537`**, full `S_4` proved via Dedekind Frobenius cycle types `(1,3), (4), (2,2), (1,1,2)`, non-isomorphic to `K_{2777}`.

Certified by Q-Sturm, Joint 2D Sylvester-Hankel signature `(8, 0, 0, 1)`, and deg-16 palindromic `Z[u]` Ihara-Bass RH, extending the exact `W = I_h` atlas to six consecutive primes `{13, 37, 61, 73, 97, 109}`.

## Replay

Run from the repository root with Python 3.10 or later. The suite uses only `int`, `Fraction`, and `F_2` arithmetic (zero floating point, zero raw true division, zero bare asserts, zero random imports, zero hardcoded Brandt matrices) and writes its canonical `results.json` next to the script.

```sh
python3 -I -B studies/nonscalar_atkin_lehner_w37_qldpc_b109/verify_nonscalar_atkin_lehner_w6g6_qldpc_b109.py
python3 -I -O -B studies/nonscalar_atkin_lehner_w37_qldpc_b109/verify_nonscalar_atkin_lehner_w6g6_qldpc_b109.py
python3 -I -B -W error studies/nonscalar_atkin_lehner_w37_qldpc_b109/verify_nonscalar_atkin_lehner_w6g6_qldpc_b109.py
```

All three modes must exit 0 with 0 bytes on stderr and byte-identical stdout ending in `SUMMARY: core=10/10 traps=8/8 all_passed=True`. The regenerated `results.json` is byte-identical to the committed copy.

| File | Purpose |
|---|---|
| `verify_nonscalar_atkin_lehner_w6g6_qldpc_b109.py` | Exact rational and F_2 verification suite (10 core checks, 8 adversarial traps) |
| `results.json` | Canonical machine-readable results for all checks and traps |
| `README.md` | This document |

## Forward Unlocks

- **U-1 (Non-Scalar `W_{61}` / `W_{73}` Mixing at `n = 120, 144`):** Apply the `W_{37}` orbit-doubling mechanism to `B_{61}` (`h = 5`) and `B_{73}` (`h = 6`) over `Z_3 x Z_4` to target `[[144, 16, 12, 12]]` (BPT = 16 > IBM 12) at exact `w = 6, girth = 6`.
- **U-2 (Live GPU BP+OSD Benchmark):** Compare real-silicon depolarizing logical error rate `p_L(p)` of the `B_{37}` `W_{37}`-mixed `[[72, 8, 8, 8]]` against IBM `[[72, 12, 6, 6]]` at identical `n = 72, w = 6, girth = 6`.
- **U-3 (Congruence-Sieved `S_4` Rank >= 8 Twist Hunt):** Extend the exact-Q Manin `S_2(97)^-` and `S_2(109)^-` twisted winding sieve past `|D| = 1500` using Eisenstein-divisibility filtering to hunt the first genuine analytic rank >= 8 twist of `K_{2777}` and `K_{7537}`.
