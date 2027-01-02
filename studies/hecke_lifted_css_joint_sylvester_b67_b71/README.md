# Hecke-Commuting Lifted-Product CSS Codes, Joint 2D Sylvester-Hankel Certificate, and From-Scratch B_67 / B_71 Brandt Algebras

Exact rational and F_2 verification suite covering three pillars: (1) Hecke-commuting lifted-product and bivariate-bicycle quantum CSS LDPC codes, (2) a joint 2D commuting Sylvester-Hankel congruence certificate, and (3) from-scratch quaternion Brandt algebras B_{67,inf} and the largest Ogg-Monster prime B_{71,inf} with explicit bijective Tschirnhaus ring isomorphisms.

Everything is computed from scratch in pure Python stdlib using `int` and `Fraction` arithmetic only: zero floating-point values, zero raw int/int division, zero bare asserts, zero hardcoded Brandt matrices, zero external dependencies.

## Files

| File | Purpose |
|---|---|
| `verify_hecke_lifted_css_b67_b71_joint_sylvester.py` | Self-contained exact verifier (10 core checks, 8 adversarial traps) |
| `results.json` | Canonical deterministic output of the verifier |
| `README.md` | This document |

## Pillar 1: Hecke-Commuting Lifted-Product and Bivariate-Bicycle Quantum CSS LDPC Codes

Exact Hecke commutation `B_p(l_1) B_p(l_2) = B_p(l_2) B_p(l_1)` directly enforces CSS orthogonality `H_X H_Z^T = A_1 A_2 + A_2 A_1 = 0 (mod 2)` for `H_X = [A_1 | A_2]`, `H_Z = [A_2^T | A_1^T]`, without requiring symmetry of the lift matrix `W`.

- `B_61` (`W = I_5`) cyclic lifts hit exact `[[40, 8, 4, 4]]` (BPT = 16/5 = 3.2, beating the HGP `[[450, 50, 4]]` reference BPT = 16/9), `[[50, 2, 6, 6]]`, and `[[60, 4, 6, 6]]` (BPT = 12/5).
- `B_37` (`W = I_3`) arithmetic bivariate-bicycle codes over `Z/m_1Z x Z/m_2Z` are strictly 8-regular (`w_X = w_Z = 8`), climbing from `[[36, 4, 4, 4]]` and `[[48, 8, 4, 4]]` to `[[72, 6, 6, 6]]` (BPT = 3, d = 6).
- Controlled `n = 60` head-to-head (`V = 10`, `deg = 4`, `w = 10`): the non-Ramanujan `Barbell(q = 3)` freezes at `[[60, 12, 4, 4]]` (BPT = 16/5) because closed-neighborhood clique twins `(2, 3)` generate an explicit weight-4 logical operator for every `m >= 2`, capping `d <= 4`. Replacing it with the Ramanujan `Paley(5)`-repaired barbell (`max |lam_nt| = sqrt(5) < 2 sqrt(3)`) shatters the ceiling to `[[60, 8, 6, 6]]` (BPT = 24/5 = 4.8, +50% distance and +50% BPT).
- Non-symmetric `W != I_h` levels remain CSS-valid from commutation alone while breaking `d_X = d_Z` symmetry: `B_67` gives `[[36, 4, 4, 3]]` and `B_71` gives `[[42, 2, 1, 6]]`.

## Pillar 2: Joint 2D Commuting Sylvester-Hankel Certificate

Exact Q congruence inertia on the bivariate localizing quadruple `(H_0, L^(1), L^(2), L^(12))` inverts all four spectral quadrants `(c_{++}, c_{-+}, c_{+-}, c_{--})`:

- Separates three equal-marginal commuting spectra `(2,0,0,2)`, `(0,2,2,0)`, `(1,1,1,1)` under dense orthogonal similarity `Q D Q^T`.
- Catches `L^(12)`-alone blindness (trap T03) and rank-deficient monomial bases (`rank(H_0) = 3 < 4`, trap T04).
- Certifies all six from-scratch Brandt pairs `(B_p(2), B_p(3))` for `p in {37, 41, 53, 61, 67, 71}` as exact `(h(p)-1, 0, 0, 1)`: all cuspidal eigenpairs lie inside the 2D Ramanujan box, with the unique violation at the Eisenstein pair `(3, 4)`.
- Also verifies Paley(5, 13, 17) repaired barbells (`H_0 = (5,0,0)`, `L = (4,1,0)`) and the AR(1) Robin-Kalman commutation identity `((q^2-1)/q) K_N(1/q)^{-1} = M_N(q) + ((q-1)^2/q) I`.

## Pillar 3: From-Scratch B_{67,inf} and Largest Ogg-Monster B_{71,inf} with Tschirnhaus Isomorphisms

- `B_{67,inf}` (`h = 6`, units `[2,2,2,2,2,4]`, mass = 11/4) splits via `B(67)` into `67a1` (5/5 live F_ell point-count match) plus two distinct non-isogenous `Q(sqrt(5))` abelian surfaces (`67b` at `W = -1`, `67c` at `W = +1`), certified by Q-Sturm and a degree-10 palindromic `Z[u]` Ihara-Bass RH check.
- `B_{71,inf}` (`h = 7`, units `[2,2,2,2,2,4,6]`, mass = 35/12) satisfies `B_71(71) = I_7` identically (largest Ogg-Monster genus-0 prime, `g(X_0^+(71)) = 0`) and breaks out of `D_K = 148` into twin non-isogenous 3D newforms `71a`, `71b` sharing the Fermat-prime discriminant `D_K = 257 = 2^8 + 1` (`S_3` cubic), colliding identically at `ell = 7` as `(x^3 - 2x^2 - 16x + 24)^2`, certified by Q-Sturm and a degree-12 palindromic `Z[u]` Ihara-Bass RH check.
- Certified explicit bijective Tschirnhaus ring isomorphisms (`g(f(x)) = x`, `f(g(y)) = y`): the `D_K = 148` triple collision (`B_53(2) <-> B_61(2)` via `z = -x`; `B_53(2) <-> B_41(3)` via `y = x^2 + x - 2`, `x = y^2 + y - 3`) and the `D_K = 257` twin collision (`71a(2) <-> 71b(2)` via `y = x^2 - 3`, `x = -y^2 - y + 3`), plus the non-isomorphism `K_148 != K_257` (trap T06: `148 * 257` is not a square, so zero Tschirnhaus maps exist).

## Negative-Control Traps (all 8 caught)

| Trap | What it proves |
|---|---|
| T01 | A non-commuting broken lift fails CSS orthogonality (commutation is necessary, not incidental) |
| T02 | Barbell clique-twin weight-4 logical operator caps distance at `d <= 4` for all `m >= 2` |
| T03 | 1D marginal and `L^(12)`-alone inertia are blind to the joint quadrant structure |
| T04 | Rank-deficient 2D monomial basis undercounts and fails the full-rank sufficiency gate |
| T05 | Non-Ramanujan perturbed 2D spectra are caught by the joint certificate |
| T06 | `K_148 != K_257`: cross-discriminant non-isomorphism (no Tschirnhaus map exists) |
| T07 | Non-Ogg `B_67(67) != I_6` contrasted with Ogg-Monster `B_71(71) = I_7` |
| T08 | Truncated BFS at `h = 6` misses Eichler mass on `B_71` (mass gap > 0 vs target 35/12) |

## Reproduction (3-mode parity)

Run from the repository root with Python 3.10 or later:

```sh
python3 -I -B studies/hecke_lifted_css_joint_sylvester_b67_b71/verify_hecke_lifted_css_b67_b71_joint_sylvester.py
python3 -I -O -B studies/hecke_lifted_css_joint_sylvester_b67_b71/verify_hecke_lifted_css_b67_b71_joint_sylvester.py
python3 -I -B -W error studies/hecke_lifted_css_joint_sylvester_b67_b71/verify_hecke_lifted_css_b67_b71_joint_sylvester.py
```

All three modes must exit 0, produce zero bytes on stderr, and produce byte-identical stdout:

```
SUMMARY: core=10/10 traps=8/8 all_passed=True sha256=aa4f8308d587
```

The verifier rewrites `results.json` next to itself (override with `--out`); the regenerated file is byte-identical to the committed one (SHA-256 `aa4f8308d58751a1efa298838c44a28f4b181b7c8514ae6381914b9cf26701d2`). Stdout SHA-256 is `047946466ba95196aa96e6a1fa592d89b57f26835fc832b17908a71697f263be` (66 bytes).
