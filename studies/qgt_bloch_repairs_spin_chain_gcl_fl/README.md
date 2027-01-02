# Exact QGT Bloch-Band Repairs, 1D Spin-Chain Work Extraction, GCL Threshold Inversion, and Discrete FL/MoE Operators

A pure-stdlib, zero-float, exact-rational verification study. Every quantity below is computed with
Python `int` and `Fraction` arithmetic only: no floats, no `float()` calls, no third-party packages,
no bare `assert` statements. The oracle `verify_qgt_spin_chain_gcl_fl.py` runs 8 core checks
(`C01`..`C08`) and 8 adversarial traps (`T01`..`T08`); all 8 checks pass and all 8 traps are caught.
Running the script regenerates `results.json` in this directory and prints the same bytes to stdout.

## Contents

- `verify_qgt_spin_chain_gcl_fl.py` - the exact oracle (stdlib only: `collections`, `fractions`,
  `hashlib`, `itertools`, `json`, `os`, `sys`).
- `results.json` - generated output of the oracle (byte-identical to its stdout).
- `README.md` - this exposition.

## Pillars

### 1. Exact Q(i) Fubini-Study Quantum Geometric Tensor and 3 Printed-Error Repairs (arXiv:1303.4643v2)

For the massive 2D Dirac Bloch Hamiltonian `H^{TI}(k)` of Neupert, Chamon, and Mudry
("How to Measure the Quantum Geometry of Bloch Bands"), the oracle differentiates the exact
`Q(i)`-rational eigenvectors at Pythagorean rational points, e.g.
`(v, k1, k2, m, eps, norm) = (1, 72, 96, 35, 125, 200)`, and verifies:

- The Bloch-Stokes identity: the eigenvector-derived QGT equals the closed-form Bloch-sphere
  expression `Q_{mu,nu} = (1/4)(d_mu d_hat . d_nu d_hat - i d_hat . (d_mu d_hat x d_nu d_hat))`.
- Exact rank-1 Kahler saturation: `det Q^{11} = det g - omega_12^2 == 0` identically
  (at the sample point `det Q = (0, 0)` exactly, with
  `g11 = 10441/976562500`, `g22 = 6409/976562500`, `g12 = -1728/244140625`,
  `omega12 = -7/1562500`).

Three printed algebraic errors in the published v2 are caught and repaired exactly (`T03`):

1. **Eq. (11) sign flip.** The printed identity writes
   `sum_a A_mu^{1a} A_nu^{a1} = -Q^{11}_{mu,nu}`; the exact computation gives `+Q^{11}`
   (`A12 * A21 == Q` componentwise). The printed sign inverts the positive noise power
   `S_{mu,mu}(w) >= 0` into negative values.
2. **Eq. (17) 2x real-metric inflation.** The printed matrix doubles the real symmetric metric
   `g_{mu,nu}` while leaving `omega_12` un-doubled, producing a spurious rank-2 determinant
   `det Q^{11}_{Eq.17} = 3 v^4 m^2 / (16 eps^6)`, which at the sample point equals
   `147/2441406250000 != 0`, instead of the exact rank-1 Kahler saturation `det g - omega_12^2 == 0`.
3. **Eq. (18a) band-edge Kahler saturation.** Propagating the 2x bug misses the band-edge
   saturation. The repaired noise spectrum
   `S_{mu,mu}(w) = +(pi v^2 / (2 Lambda^2)) (w + 4 m^2 / w)` satisfies
   `S_11 + S_22 - 2|S_12| = (pi v^2 / (Lambda^2 w)) (w - 2m)^2 >= 0`,
   with exact equality at the band edge `w = 2m` (verified gap values in units of
   `pi v^2 / Lambda^2`: `w=2m -> 0`, `w=3m -> 1`, `w=4m -> 3`, `w=5m -> 27/5`).

### 2. Exact 1D Spin-Chain Quantum Work Extraction (arXiv:2612.49181v1)

For the 1D local Ising Gibbs states of Mori, Watanabe, and Takagi
("Universal work extraction for correlated quantum states on 1D spin chains"), at exact Boltzmann
weight `w = 2` (so `q_J = 1/5`):

- **Uniform factorization (Def. 3 / Lemma S.18).** Exact open-chain partition function
  `Z_n = 2 (w + w^{-1})^{n-1}` with marginal consistency for `n = 1..8`; the uniform factorization
  constant is exactly `eta = (w^2 + 1)/2 = 5/2`. Two-block cut ratios lie exactly in
  `[2/5, 8/5] = [eta^{-1}, eta]` and three-block (two-cut) ratios exactly in
  `[4/25, 64/25] = [eta^{-2}, eta^2]`.
- **Measure-and-prepare GPO.** The exact Gibbs-preserving operation on `n = 4` satisfies
  `Lambda(sigma_4) = sigma_4` exactly (parity split `pA = 17/25`, `pB = 8/25`), while mapping a pure
  ferromagnetic input to a strictly distinct state.
- **Appendix F.2 Theorem S.34 unbounded-range separation.** For range-`ell` Ising states,
  `Z_{n,ell} = 2^{min(n,ell)} (w + w^{-1})^{max(n-ell,0)}` and the exact Renyi-2 factor
  `2^n sum_x p(x)^2 = (34/25)^{max(n-ell,0)}` stay uniformly positive for fixed `ell`, yet
  `rho_n^{Psi(n)} = (I/2)^{x n}` forces the composite Stein exponent to `0` (`T02`): any uniform
  test with Type-I error `<= 1/4` has Type-II error `>= 3/4`, capping the exponent at
  `log(4/3)/n -> 0`.
- **All-to-all Curie-Weiss breakdown (`T01`).** Constant-`eta` factorization fails for all-to-all
  coupling: the max/min factorization ratio grows as `w^{2 m^2} = 2^{2 m^2}` (exact values
  `4`, `256`, `262144` for `m = 1, 2, 3`), a super-exponential breakdown.

### 3. Graph Canonical Labeling Rooted Refinement Threshold (b(G), t(G)) Hierarchy Inversion

The oracle implements the exact 1-WL complementation degree `b(G)` (`def::residual`) and rooted
refinement threshold `t(G)` (`def::threshold`) of the graph canonical labeling reference proof
chapters, with bitmask adjacency and exact individualization-refinement canonical codes:

- **`prop::powers` certified.** For the cycle powers `C_{4m+1}^m` with `m = 1, 2, 3, 5, 8`:
  `Delta = b = 2m` and `t = 2` exactly.
- **Minor vs topological-minor separation (`T04`).** The binary-tree blowup `K_5^{tree}`
  (30 vertices, max degree 3) contracts to a `K_5` minor (5 connected branch sets, all 10 clique
  edges present) yet contains zero vertices of degree `>= 4`, hence no `K_5` subdivision:
  minor does not imply topological minor.
- **Hierarchy inversion (`C05`, `T05`).** Evaluated live on CFI and Paulus benchmarks:
  - `CFI_0/1(K_4)`: 16 vertices, `Delta = b = t = 6`, 1-individualization 1-WL cells `[1, 6, 9]`.
  - `CFI_0/1(K_5)`: 40 vertices, 3-WL-blind, `Delta = b = 16`, cells `[1, 1, 6, 16, 16]`,
    giving rooted threshold **`t = 6`**.
  - All **15/15** non-isomorphic Paulus `SRG(25,12,5,6)`: 25 vertices, 2-WL-blind,
    `Delta = b = 12`, cells `[1, 12, 12]`, giving **`t = 12`** for every one.

  Thus the 3-WL-blind `CFI(K_5)` has **half** the rooted refinement threshold of every 2-WL-blind
  Paulus SRG (`6 < 12`) despite higher degree (`16 > 12`) and higher WL dimension (`4 > 3`):
  neither degree nor WL dimension monotonically controls `t(G)`.

### 4. Exact Discrete Operators Across Classical Computing, Looped MoE, and Federated Optimization

- **Babbage DE2 conditional carry-latch (`C06`, `T06`).** Exact integer replay of all 10,000 rows
  (20,000 addition groups) of the Difference Engine No. 2 seventh-order polynomial table, checked
  against an exact 31-digit two-turn arm simulation for rows 0..199: exactly **1,703 / 20,000**
  groups need a second pass, giving 21,703 vs 40,000 revolutions, an exact saving of
  `18297/40000 = 45.7425%`. Without the conditional second sweep, row 144 suffers a silent
  exactly-`10^16` error. Additionally, the C99 hex literals of the 10-operation `exp2` approximation
  are parsed into exact dyadic `Fraction` values (zero floats), verifying the strict `0+`-error
  ordering `rounded10 (1.7763e-15) < 2.1918e-15 < balanced10 (2.6645e-15) < ref10 (3.5527e-15)`:
  the balanced scheme beats the continuous-real bound claim only in binary64, not on the real line.
- **Looped MoE Krasnoselskii-Mann write gate (`C07`, `T07`).** Exact accounting of the looped MoE
  reference design (sparsity 64 / 128 / 144 experts, physical depth 48 doubled to effective 96 by
  3x middle-24 looping, active weights 7.04B single-pass vs 13.19B looped, i.e. `123/40 B` per
  middle-24 pass plus `793/200 B` outer/embed). For the write gate at zero init (`lambda = 1/2`),
  the Krasnoselskii-Mann iteration preserves the fixed point, halves the switchover jump, and turns
  the ungated mode-2 blowup `19683/256` at pass `p = 9` into the exact contraction `1/131072`
  (gated errors `1/2, 1/32, 1/512, 1/8192, 1/131072` at `p = 1, 3, 5, 7, 9` vs ungated
  `3, 27/4, 243/16, 2187/64, 19683/256`).
- **Federated non-IID quadratics (`C08`, `T08`).** On the 2-client non-IID quadratic problem
  (`a1 = 1, t1 = 0, a2 = 3, t2 = 4`, so `w* = 3`, with `K = 3` local steps and `eta = 1/5`):
  - **FedAvg** converges to the biased fixed point `234/89`, bias exactly `-33/89`.
  - **FedProx** (fixed `eta`, finite `K`) has non-monotone bias: at `mu = 1` the fixed point is
    `186/71` with bias `-27/71`, whose magnitude exceeds FedAvg's `33/89`; at `mu = 8` the local
    multiplier is `-6/5` with `|-6/5| > 1`, so it diverges. Even the exact inner-solve limit
    stays biased for every finite `mu` (`12/5` at `mu = 1`, `30/11` at `mu = 4`).
  - **SCAFFOLD** (control-variate Option II) has the unique zero-bias fixed point
    `(w*, c1*, c2*) = (3, 3, -3)`, verified as an exact fixed point of the round operator, with
    absolute error `1.1105e-18` after 40 rounds from zero init.

## Reproduction

From the repository root:

```bash
python3 -I -B studies/qgt_bloch_repairs_spin_chain_gcl_fl/verify_qgt_spin_chain_gcl_fl.py
```

Or from inside this study directory (fully standalone, zero external dependencies; `results.json`
is rewritten next to the script in both cases):

```bash
cd studies/qgt_bloch_repairs_spin_chain_gcl_fl
python3 -I -B verify_qgt_spin_chain_gcl_fl.py
```

Exit code is `0` iff all 8 checks pass and all 8 traps are caught; the full exact-rational record
is emitted to stdout and to `results.json`.

## Verification Receipts (3-Mode Byte-Identical)

All three isolated modes exit `0` with empty stderr (`0 B`) and byte-identical stdout:

| Mode | Exit | stderr | stdout SHA-256 |
| --- | --- | --- | --- |
| `python3 -I -B` | 0 | 0 B | `fa3cf116868d4f3b2dca51227dabd46ea765e364c770f3b76f406452e68a8927` |
| `python3 -I -O -B` | 0 | 0 B | `fa3cf116868d4f3b2dca51227dabd46ea765e364c770f3b76f406452e68a8927` |
| `python3 -I -B -W error` | 0 | 0 B | `fa3cf116868d4f3b2dca51227dabd46ea765e364c770f3b76f406452e68a8927` |

- Core checks: **8/8 PASS** (`C01`..`C08`); adversarial traps: **8/8 CAUGHT** (`T01`..`T08`).
- AST audit of the oracle: **0** `ast.Assert` nodes, **0** float literals, **0** `float()` calls,
  stdlib-only imports.
- `results.json` is byte-identical to the oracle stdout (SHA-256 above); the payload self-digest
  recorded inside `results.json` is
  `198dfeaffd42be856a8c2348fdd05d71e4b1b68eaa628a54e8f60a59bb40ca7e`.
