# Cosmic Censorship, Dynamical Systems, and Three Cross-Domain Exact Unifications

A pure-stdlib, zero-float, exact-rational verification study. Every quantity below is computed with
Python `int` and `Fraction` arithmetic only: no floats, no `float()` calls, no third-party packages,
no bare `assert` statements. The oracle `verify_cosmic_censorship_dynamical_unifications.py` runs
9 core checks (`C01`..`C09`) and 8 adversarial traps (`T01`..`T08`); all 9 checks pass and all 8
traps are caught. Running the script with `--json results.json` regenerates `results.json` in this
directory.

## Contents

- `verify_cosmic_censorship_dynamical_unifications.py` - the exact oracle (stdlib only:
  `fractions`, `hashlib`, `json`, `sys`).
- `results.json` - generated output of the oracle.
- `README.md` - this exposition.

## Reproduction

```bash
python3 -I -B verify_cosmic_censorship_dynamical_unifications.py
python3 -I -O -B verify_cosmic_censorship_dynamical_unifications.py
python3 -I -B -W error verify_cosmic_censorship_dynamical_unifications.py
python3 -I -B verify_cosmic_censorship_dynamical_unifications.py --json results.json
```

All three run modes exit 0, emit 0 bytes on stderr, and produce byte-identical stdout
(SHA-256 `d5adb159157e58682faab0d8834ac169ccf729531b53fc290b10a97387e987f6`).
Expected summary line:

```
VERDICT: ALL_CHECKS_PASSED | CORE: 9/9 PASS | TRAPS: 8/8 FIRED | PAYLOAD_SHA12: 488d2eb632a3
```

AST gate on the committed script: 0 `ast.Assert` statements, 0 `float()` calls, 0 float literals,
stdlib-only imports.

## 1. Cosmic Censorship and Exact GR Geometry (C04, trap T02)

- **Compton-to-Planck scale gap.** With exact CODATA 2022 SI constants as terminating-decimal
  `Fraction`s, `(lambda_{C,e} / l_P)^2 = (hbar * c) / (G * m_e^2)` is certified to lie strictly
  between `(2.38e22)^2` and `(2.40e22)^2`, i.e. `(lambda_{C,e} / l_P)^2 > 5.66e44`: the electron
  Compton wavelength sits more than 22 orders of magnitude above the Planck length, so a pure
  classical vacuum cannot persist down to Planck scales (pair creation terminates it).
- **Exact Kerr horizons.** At `(M, a, Q) = (5, 3, 0)`: `Delta = M^2 - a^2 - Q^2 = 16 = 4^2`, giving
  exact rational horizons `r_+ = 9`, `r_- = 1` with `r_+ * r_- = a^2 + Q^2 = 9` and
  `r_+ + r_- = 2M = 10`.
- **Buchdahl compactness wall.** The static bound `2M/R <= 8/9` is sharp: at `2M/R = 8/9`,
  `1 - 2M/R = 1/9 = (1/3)^2` and the central-pressure denominator `3*sqrt(1 - 2M/R) - 1` vanishes
  exactly; at the sub-Buchdahl value `2M/R = 3/4` it equals `+1/2 > 0` (finite central pressure).
- **Trap T02.** A super-extremal Kerr-Newman configuration with `a^2 + Q^2 = 5/4 > M^2 = 1` has
  `disc = -1/4 < 0` (no real horizon), and `2M/R = 9/10` violates Buchdahl since
  `9 * (1 - 9/10) = 9/10 < 1`.

## 2. Complexity and Dynamical Systems Operators

### 2.1 Square-root space and catalytic tree evaluation (C01, trap T03; arXiv:2502.17779v1)

- **AM-GM optimal block size.** For `T = t * log(t) = 1024^2`, the space function
  `S(b) = b + T/b` attains its unique minimum `2*sqrt(T) = 2048` at `b* = 1024`, strictly beating
  every `b` in `{64, 256, 512, 1023, 1025, 2048, 4096}`.
- **Beats Hopcroft-Paul-Valiant.** At `t = 2^20` (so `log2(t) = 20`),
  `(t / log2 t)^2 / (t * log2 t) = 2^20 / 8000 = 131.072 > 131`: the square-root-space bound beats
  the classic `t / log t` bound by more than 131x (squared).
- **Exact Cook-Mertz catalytic evaluation over `F_101`.** The degree-2 finite difference
  `Delta^2[(c1 + j*g)(c2 + j*h)] / 2 = (P(2) - 2*P(1) + P(0)) / 2 == g * h (mod 101)` is independent
  of the dirty catalytic registers `(c1, c2)`, and the uncomputation steps
  `c1 <- c1 - 2g`, `c2 <- c2 - 2h` restore `(c1, c2)` bit-for-bit. Verified on 4/4 exact test
  vectors, each computing `y <- y + g*h (mod 101)` into a dirty target register.
- **Trap T03.** A non-catalytic overwrite (`c1 = g` instead of reversible `+=`/`-=`) destroys the
  dirty work register (exact witness: `83 -> 14`), breaking Cook-Mertz space reuse.

### 2.2 `SL(2,Z)` Anosov dichotomy (C02, trap T04; arXiv:2612.45457v1)

- **Hyperbolic Arnold cat map** `A = [[2,1],[1,1]]` (`det = 1`, `tr = 3 > 2`): exact Fibonacci
  growth `A^k = [[F_{2k+1}, F_{2k}], [F_{2k}, F_{2k-1}]]` verified for `k = 1..8`
  (`F_17 = 1597`), positive Lyapunov exponent.
- **Elliptic rotation** `E = [[0,-1],[1,0]]` (`tr = 0 < 2`): `E^4 = I` with `E^2 != I` (order 4,
  zero Lyapunov exponents). **Parabolic shear** `P = [[1,1],[0,1]]` (`tr = 2`):
  `P^8 = [[1,8],[0,1]]` (linear growth).
- **Trap T04.** A tiny `SL(2,Q)` perturbation `eps = +-1/1000` splits the parabolic shear
  (`tr = 2`) into a hyperbolic matrix with `tr = 2001/1000 > 2` and an elliptic matrix with
  `tr = 1999/1000 < 2`, both with `det = 1` exactly: the parabolic regime is structurally unstable.

### 2.3 Collatz descent door: exact finite results and an honest negative (C03, trap T01)

- **Exact accelerated Syracuse orbit of `x_0 = 27`:** 41 odd steps, 111 raw steps, and the exact
  affine identity `2^S * x_m == 3^m * x_0 + C(a)` holds at every prefix `m = 1..41`, where
  `C(a) = sum_{j=0}^{m-1} 3^{m-1-j} * 2^{S_j}` with `S_j = sum_{r<j} a_r` the cumulative halving
  counts.
- **Trivial cycle:** `(2^2 - 3^1) * x_0 = 1` gives exactly `x_0 = 1`.
- **2-adic majority descent:** 23 of the 32 odd residue classes mod 64 are certified to descend
  below their start within at most 4 odd steps (strict majority).
- **Honest negative scope (trap T01).** Finite-block descent density is NOT a global proof. The
  very same cycle equation `(2^S - 3^m) * x_0 = C(a)` admits the nontrivial negative-integer cycle
  `-5 -> -7 -> -5` (with `a = (1,2)`, `m = 2`, `S = 3`) and the positive `5x+1` cycle
  `13 -> 33 -> 83 -> 13`. The global Collatz conjecture remains open; nothing in this study claims
  otherwise.

## 3. Three Exact-`Q` Cross-Domain Algebraic Unifications

### 3.1 Unification I: all-depth predictive coding == Catalan Jacobi operator (C05, C09, trap T05)

Let `H_eq(L) = D_eq^T D_eq` be the equilibrated predictive-coding Hessian at depth `L` (with `D_eq`
bidiagonal, diagonal 1 and subdiagonal -1), so `H_eq(L)` is tridiagonal with diagonal
`(2, 2, ..., 2, 1)` and off-diagonal `-1`. Let `J_Cat(L)` be the monic Catalan orthogonal-polynomial
Jacobi matrix (diagonal `(1, 2, ..., 2)`, off-diagonal `+1`), and let `P_L(x)` be the monic Catalan
OPs: `P_0 = 1`, `P_1 = x - 1`, `P_{k+1} = (x - 2) P_k - P_{k-1}`. The oracle certifies, for all
depths `L = 1..16`:

- **Explicit reversal-sign conjugation:** `S R J_Cat(L) R S == H_eq(L)`, where `R` is the index
  reversal permutation and `S = diag((-1)^i)`.
- **Characteristic polynomial identity:** `det(x I_L - H_eq(L)) == P_L(x)` (verified at
  `x in {0,1,2,3,4,5}` for `L = 1..8`).
- **Equilibrium-to-Hankel bridge:** `det(4 I_L - H_eq(L)) == P_L(4) == 2L + 1 == det H_{L-1}(R C)`,
  linking equilibrium stability directly to the Rosati-Catalan Hankel determinant
  (`det H_d(R C) = 2d + 3`, evaluated at `d = L - 1`); the bridge is verified for `L = 1..12` and
  the `2L + 1` values for `L = 1..16`.
- **Brownian Green's inverse:** `(H_eq(L)^{-1})_{ij} == min(i+1, j+1)` and
  `tr(H_eq(L)^{-1}) == L(L+1)/2` for all `L = 1..16`.
- **Sharp stability bound `alpha <= 1/2`:** every eigenvalue of `H_eq(L)` lies in `(0, 4)`, so the
  predictive-coding step `I_L - (1/2) H_eq(L)` strictly contracts the Lyapunov energy
  `V(x) = x^T H_eq x` (verified over 20 exact steps on an alternating stress vector).
- **Trap T05.** At `alpha = 1 > 1/2`: `P_2(2) = det(2 I_2 - H_eq(2)) = -1 < 0` and the Lyapunov
  energy explodes by a factor of exactly `102845 > 10^4` in 12 steps.

### 3.2 Unification II: exact 2x2 global `R_abs` realization and the nilpotent-`V` no-go (C06, trap T06)

Over the dual-number ring `F_2[eta]/(eta^2)` (elements as pairs `(a, b) = a + b*eta`, `eta^2 = 0`):

- **Exact global realization.** The 2x2 matrices
  `F = [[1, 0], [eta, 0]]`, `V = [[0, 0], [0, 1]]`, `d = [[eta, 1], [0, 0]]`
  satisfy all five global `R_abs` matrix laws at `p = 2`:
  `F V = 0`, `d F = 0`, `V d = 0`, `F d V = d + eta * I_2`, `d^2 = eta * d != 0`, `d^3 = 0`,
  with both `F^2 = F` and `V^2 = V` idempotent.
- **Trap T06 (nilpotent-`V` Fitting no-go).** If `V` is nilpotent (`V^k = 0`), then reducing the
  global law `F d V = d + eta * I` mod `eta` gives `d_0 = F_0 d_0 V_0`; iterating `k` times forces
  `d_0 = F_0^k d_0 V_0^k = 0`, hence `d = eta * d_1` and `d^2 = 0` identically. The oracle also
  exhibits the earlier 4x4 nilpotent-`V` realization (`V^2 = 0`) failing the global
  `F d V = d + eta * I_4` law, confirming the obstruction is real and the idempotent-`V` 2x2
  realization is the correct repair.

### 3.3 Unification III: universal projector Cayley-circle law `T_g(Pi) = I - g Pi` (C07, traps T07, T08)

For any Hermitian projector (`Pi^dag = Pi = Pi^2`) and scalar `g`, the oracle proves over exact
`Q(i)` (Gaussian rationals) and `Q(omega)` (Eisenstein rationals, `omega^2 + omega + 1 = 0`):

- **Cayley-circle identity:** `T_g(Pi)^dag T_g(Pi) == I - (2 Re(g) - |g|^2) Pi == I - (1 - |1 - g|^2) Pi`,
  verified at 5 exact points over `Q(i)` on a rank-1 projector built from the unit vector
  `u = (1/3, 2i/3, 2/3)`.
- **Unitary complex-reflection attention:** the Pythagorean points `g = (2 - 4i)/5` and
  `g = (8 - 12i)/13` satisfy `|1 - g|^2 = 1`, so `T_g^dag T_g == I` identically (zero norm loss).
- **Singlet swap circle:** `a = (1 - 2i)/5` satisfies `|a|^2 = Re(a) = 1/5`, and the doubled point
  `2a = (2 - 4i)/5` is exactly unitary.
- **Eisenstein reflections:** over `Q(omega)`, `g = -omega` gives an order-6 unitary reflection
  (`T_{-omega}^6 == I`, `T^2 != I`, `T^3 != I`); `g = 2` is the order-2 Householder reflection.
- **Real symmetric case:** contraction holds iff `g in [0, 2]`.
- **Trap T07.** `g = 1` collapses `T_1(Pi)` to a singular sink (`det = 0`, rank drop), and
  `g = 5/2` over-relaxes with `|1 - g|^2 = 9/4 > 1` (expansion).
- **Trap T08.** Replacing the idempotent `Pi` by the non-idempotent `(3/2) * Pi` breaks the
  Cayley-circle unitarity at `g = (2 - 4i)/5` with exact unitarity defect squared `9/25 > 0`.

### 3.4 Structure-preserving state evolution (C08)

The exact rational `SU(2)` Cayley transform `U = (I - A)(I + A)^{-1}` for the skew-Hermitian
`A = [[i/2, 1/2], [-1/2, -i/2]]` in `su(2)` satisfies `U^dag U == I_2` and `det(U) == 1` exactly,
and evolving the initial state `psi_0 = (3/5, 4i/5)` for 20 exact steps conserves the norm with
zero drift (norm exactly 1 at every step).

## Trap Table

| ID | Obstruction caught | Exact witness |
|----|--------------------|---------------|
| T01 | Cycle equation admits non-global Collatz behavior | `-5 -> -7 -> -5`; `5x+1`: `13 -> 33 -> 83 -> 13` |
| T02 | Super-extremal Kerr-Newman and Buchdahl violation | `disc = -1/4 < 0`; `2M/R = 9/10 > 8/9` |
| T03 | Non-catalytic overwrite destroys dirty register | `83 -> 14` |
| T04 | Parabolic shear splits under `eps = +-1/1000` | `tr = 2001/1000` (hyperbolic) vs `1999/1000` (elliptic) |
| T05 | Predictive-coding step `alpha = 1` exceeds sharp bound | `P_2(2) = -1 < 0`; energy ratio `102845 > 10^4` |
| T06 | Nilpotent-`V` Fitting no-go for global `R_abs` | `V^2 = 0 => d^2 = 0`; 4x4 fails `F d V = d + eta*I` |
| T07 | Projector sink collapse and over-relaxation | `det T_1 = 0`; `|1 - 5/2|^2 = 9/4 > 1` |
| T08 | Non-idempotent projector breaks Cayley-circle unitarity | defect squared `= 9/25 > 0` |

## Honest Negative Scopes

- **Collatz:** only finite-orbit identities and finite-block descent density are certified; the
  global conjecture is open and explicitly not claimed (T01).
- **Cosmic censorship:** the scale gap, horizon algebra, and compactness bound are exact
  rational/algebraic facts; no claim is made about full nonlinear GR dynamics.
- **Catalytic space:** the Cook-Mertz construction is certified on depth-2 tree evaluation over
  `F_101`, not as a full multitape TM simulation.
- **`R_abs`:** the exact realization is over `F_2[eta]/(eta^2)` at `p = 2` only.
- **Cayley-circle law:** verified on rank-1 projectors in dimension 3 over `Q(i)` and `Q(omega)`;
  the algebraic identity itself is dimension-independent.

## Provenance

- arXiv:2502.17779v1, R. Ryan Williams, "Simulating Time With Square-Root Space" (2025).
- arXiv:2612.45457v1, Jana Rodriguez Hertz, "A C^1-generic dichotomy: zero Lyapunov exponents or
  stable ergodicity".
- github.com/lukehutch/no-naked-singularities, physical cosmic censorship and vacuum
  naked-singularity analysis.
- github.com/taitin916/solutions-from-equation-to-equality, Collatz descent door (exact Syracuse
  and cycle equations).
- CODATA 2022 exact SI constants (`hbar`, `c`, `G`, `m_e`) as terminating-decimal rationals.
