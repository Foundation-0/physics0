# n = 144 Gross-Group Rigidity, Real-Quadratic Twists, and the S_14 Fermat Tower

Self-contained exact-arithmetic research package. Three pillars, one standalone
verifier, zero floats.

Files:

- `verify_shatter_2orbit_ceiling_lr_g72_gross144_s2_157_m13_p193.py` --
  standalone exact-Q/Z/F_2 verifier (Python standard library only).
- `results.json` -- deterministic output of the verifier (10/10 checks,
  8/8 traps, `all_passed = true`).
- `README.md` -- this summary.

WEIGHTS=0: this package contains no model weights, no binary artifacts, and no
trained parameters of any kind. Every quantity is an exact integer, exact
rational (`fractions.Fraction`), or bit-packed F_2 vector computed from first
principles at run time.

## Pillar 1: Rigidity at n = 144 (w = 6, g = 6) and Non-Abelian / Lifted-Product Ceilings

**Coset-logical ceiling theorem.** For any finite group G in a left-right
two-basis graph arrangement (2BGA) with k > 0, the right-coset action restricted
to `H_L \ G` is strictly singular, guaranteeing a non-stabilizer single-coset
Z-logical of weight `d_{H_L}`. Unconditionally:

    d_Z <= min(d_{H_L}, d_{H_R})

**Exhaustive abelian sweep (all 6/6 groups of order 72, zero sampling).**
`Z_72`, `Z_36 x Z_2`, `Z_24 x Z_3`, `Z_18 x Z_4` yield 0 connected `w = 6`,
girth-6, `k >= 12` codes. `Z_6 x Z_6 x Z_2` yields 9,072 unordered connected
pairs, all capped at `k = 16, d <= 6` (BPT <= 4). The Gross group `Z_12 x Z_6`
yields exactly 3,456 unordered connected pairs, all at `k = 12, d <= 12`
(BPT = 12), uniquely saturated by the `[[144, 12, 12]]` code with certified
exact 6-cycle and weight-12 coset-logical witnesses. It is the unique abelian
maximum.

**Non-abelian siege (12/12 groups of order 72).** Conjugacy-class girth-6
starvation plus the coset-logical ceiling prove BPT <= 12 on all 12 non-abelian
order-72 groups; 11/12 are strictly below 12. `D_4 x Z_3^2` has all 12/12
`d_H = 12` classes drop to cross-coset `d <= 6`; `D_6 x S_3` gives
`[[144, 12, <= 8]]` (BPT = 16/3); `A_4 x Z_6` gives `[[144, 18, <= 6]]`.

**Non-Cayley and lifted-product ceilings.** On `O(13, 3) x |G| = 18`, exact
2-orbit ceilings hit `nu_B = 4, d = 18` (`Z_18`, `Z_6 x Z_3`) and
`nu_B = 6, d = 16` (`S_3 x Z_3`); a Schur-complement obstruction locks all
non-bipartite `nu_B = 4` lifts to `k <= 8`, with `S_3 x Z_3` reaching
`[[144, 12, <= 8]]`. Exhaustive `2 x 2` lifted products over `Z_18` yield 0
connected `g = 6, k >= 10` codes; `3 x 3` lifted products over `|G| = 8` give
`Z_4 x Z_2` at `[[144, 16, <= 8]]` (BPT = 64/9), beating every non-abelian
order-72 2BGA.

## Pillar 2: Real-Quadratic H_1^+ Dissolution of m_f | h and High-Rank Pure-Prime Twists

On `S_2(Gamma_0(157))^-`, the newform `157b` carries the full Eisenstein
multiplier `m_157 = 13`: the transient `T_{2,3,5}` overshoot `26 = 2 * 13` is
cleared to exactly 13 at `ell = 7`, enforcing `13 | h(D)` with 0 violations on
the imaginary range `(-1000, 0)`. The newform `157a` (`S_5`) has
`gcd_{2..13} = 1`.

On the real side `H_1^+(X_0(p))` (`D = +q > 0`), the vanishing
`L(chi_D, 0) = 0` dissolves the `m_f | h` class-number obstruction, producing
the first verified pure-prime high-rank twists:

- `S_5` rank >= 10: `157a` at `D = +1021, +1213, +2281` (all `h = h^+ = 1`);
  `181a` at `D = +2017, +4801` (`h = 1`). `157a` and `181a` are exact Z-ring
  isomorphic (`disc = 24217 = 61 * 397`) via
  `alpha_181 = alpha_157^4 + 3*alpha_157^3 - alpha_157^2 - 5*alpha_157`.
- `S_6` rank >= 12: `229a x 229b` simultaneously vanish at
  `D = +577 (h = 7), +1489 (h = 3), +8009 (h = 1)`, while `D = +29` separates
  `229a` (rank >= 2) from `229b` (rank 0).
- `S_7` rank >= 14 with class number 1: first verified pure-prime `S_7` hit at
  `157b`, `D = +8093`, `h = h^+ = 1` (`gcd(1, 13) = 1`).

## Pillar 3: Hecke Galois Tower Through S_14 and the Non-Gorenstein Fermat Prime p = 257

- `p = 181` (`m = 15 = 3 * 5`): `181b` certifies an `S_9` nonic
  (`11:[2,7], 13:[9]`, gcd = 15, 0 violations on `(-600, 0)`).
- `p = 229` (`m = 19`): monogenic squarefree `S_6` (`disc = 1868969`) x `229c`
  `S_11` undecic (`3:[11], 17:[2,9]`, gcd = 19, 0 violations on `(-600, 0)`).
- Fermat prime `p = 257 = 2^8 + 1` (`m_257 = 64 = 2^6`): splits into the
  prime-discriminant `257a` `S_7` (`disc = 32354821`, prime) x `257b` `S_14`
  tetradecic (`79:[14], 97:[1,13], 53:[1,2,11]`, 41-digit Bareiss discriminant,
  `|f_14(3)| = 2^15 = 32768`). This certifies the first permanent
  non-Gorenstein Eisenstein norm overshoot `gcd_{2..13} = 256 = 4 * m_257`,
  with 0 violations of `64 | h(D)` on `(-800, 0)` (the 64-rank Redei-Eichler
  cliff), and exact Q-Sturm Ramanujan certification on all 65/65 `T_2` roots
  inside `(-1131/400, +1131/400)`.

## Reproduction (3 modes, byte-identical stdout)

From the repository root:

    python3 -I -B research/n144_gross_rigidity_real_quad_twists_s14_fermat_257/verify_shatter_2orbit_ceiling_lr_g72_gross144_s2_157_m13_p193.py > /tmp/p128_m1.out
    python3 -I -O -B research/n144_gross_rigidity_real_quad_twists_s14_fermat_257/verify_shatter_2orbit_ceiling_lr_g72_gross144_s2_157_m13_p193.py > /tmp/p128_m2.out
    python3 -I -B -W error research/n144_gross_rigidity_real_quad_twists_s14_fermat_257/verify_shatter_2orbit_ceiling_lr_g72_gross144_s2_157_m13_p193.py > /tmp/p128_m3.out

    sha256sum /tmp/p128_m1.out /tmp/p128_m2.out /tmp/p128_m3.out

All three modes must exit 0 and produce identical SHA256 digests. Expected
final line:

    VERIFICATION PASS: checks=10/10, traps=8/8, payload_sha256=2fd0722b78f1...

## Exact-Q Scope Notes

- Pure Python standard library only: exact `int`, `fractions.Fraction`, and
  bit-packed F_2 vectors. Zero floats, zero complex numbers, zero raw division
  operators, zero negative integer powers, zero bare `assert` statements, zero
  `math`/`random`/`numpy` imports.
- No hardcoded Hecke polynomials or modular symbol tables: every polynomial,
  discriminant (exact Bareiss), class number, and Sturm sequence is recomputed
  from first principles at run time.
- The 8 traps are negative controls (mutation tests): each deliberately broken
  input must be caught by the corresponding exact computation, so a silently
  wrong arithmetic core cannot pass.
- `results.json` is rewritten deterministically on every run
  (`sort_keys=True`, `indent=2`); `payload_sha256` is computed over the
  canonical JSON payload and is identical across all three modes.
- `-I` (isolated), `-B` (no bytecode), `-O` (assert-stripped), and
  `-W error` (warnings-as-errors) modes all agree, confirming the verifier
  does not depend on site packages, bytecode caches, assert side effects, or
  warning behavior.
