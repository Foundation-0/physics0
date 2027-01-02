# Discovery Map: Cosmic Censorship Tier I x Collatz Descent Door x Arikan Polar Martingale x Orthogonal Spectral Writes x Latent Concept Model

Cross-source operator collision study, verified end-to-end in pure stdlib `int`/`Fraction`
arithmetic (zero floats, zero bare asserts, CPU-only, no model artifacts).

- **Artifacts (`studies/cosmic_polar_collatz_orthogonal_collision/`):**
  - `verify_cosmic_polar_collatz_orthogonal.py` — pure stdlib `int`/`Fraction` verifier,
    6 pillars (`P1..P6`) + 6 adversarial traps (`T1..T6`), byte-identical stdout across
    three Python modes (`-I -B`, `-I -O -B`, `-I -B -W error`).
  - `DISCOVERY_MAP.md` (this report).
  - `README.md` — reproduction instructions.

## 1. Source Excavation & Zero-Duplication Boundary

- **Zero-overlap boundary:** a prior internal audit already covered the involution, LUT
  disjointness, SWAR, Barrett, Hadamard, and Sinkhorn operators of the polar-code research
  line, leaving the **Arikan polar Bhattacharyya channel polarization engine** untouched.
  No prior workspace hits existed for the cosmic-censorship manuscript, the Collatz
  descent-door writeup, the high-mode spectral-writes note, or the latent-concept-model
  writeup.
- **Primary sources inspected in full:**
  1. An independent no-naked-singularities manuscript (25 pages, 29 equations, 68
     machine-checked proofs, plus a 203-check script using binary64 floats and bare
     asserts) and a six-paper general-relativity arc: argues that a classical scale-free
     ($\\hbar=0$) vacuum naked-singularity PDE is mathematically valid yet physically
     impossible at finite $\\Phi_{\\mathrm{vac}} = \\ell_P^2 c > 0$, via Tier I (textbook
     QM+GR pair creation and graviton occupation collapse) and Tier II (holographic vacuum
     bandwidth).
  2. A public Collatz descent-door writeup (v11.0 with audit script and reservations
     notes): frames Collatz as a declared-scope "descent door" certifying density-1
     descent, exact cycle exclusion up to `m <= 10,781,273` (`208,338,934` vectors for
     `m <= 15`), and the individual record holder `n = 898,696,369,947` (`347` odd steps
     at mean valuation `551/347`), explicitly stating that unconditional global exclusion
     of both obstruction certificates remains open.
  3. A polar-code research note (7 machine-checked theorems) with code/algorithm specs
     only, no model artifacts.
  4. A high-mode spectral-writes note: rigid orthogonal rotation $R \\in O(d)$ aligning
     capability bands flat across open-weight models, plus double-sided null-space /
     key-lock MLP writes $\\Delta W_{\\text{down}} = (I_d - P_{\\text{prot}} P_{\\text{prot}}^\\top)\\Delta W_{\\text{raw}}(I_m - U_t U_t^\\top)$.
  5. A latent-concept-model writeup: proves calibrated softmax forces centered
     representation factorization $\\mathring{W}^\\top C \\approx \\mathring{P}^\\top L + \\mathring{b}\\mathbf{1}^\\top$
     for sparse binary word-concept codebook $P \\in \\{0,1\\}^{K \\times V}$ and context
     log-odds $L$.

## 2. Exact Operator Collisions & Scope Boundaries (P1..P6, Pure int/Fraction)

| ID | Operator & Collision | Exact 0-Float Certified Result |
|---|---|---|
| **P1** | Cosmic Censorship Tier I (0-Float Pure Fraction Upgrade) | Replaces the source script's binary64/assert style with pure-`Fraction` squared-scale CODATA 2022 arithmetic: certifies $\\Phi_{\\mathrm{vac}} = \\hbar G/c^2$, exact coupling $\\alpha_G = \\ell_P^2/\\bar{\\lambda}_{C,e}^2 = m_e^2/m_P^2 \\in (175, 176)\\times 10^{-47}$, pair ratio $8\\pi\\alpha_G \\in (440, 441)\\times 10^{-46}$, Thm 1 stability-ball shattering $\\alpha_G / 2^{-200} > 28\\times 10^{14}$, and Thm 2 graviton occupation $N_{\\mathrm{occ}}/\\kappa_{\\mathrm{GW}} \\in (204, 206)\\times 10^{-49}$ at solar $R_s$ (`< 1` for all $\\kappa \\le 10^{40}$), $(44, 45)\\times 10^{-3}$ at Hubble $R_H$ (`l=1`), and $< 10^{-121}$ at Hubble `l=2`. **Scope boundary:** certifies the exact Hubble `l=1` classicality threshold **`kappa_crit = 23`** (`N_occ > 1` for $\\kappa \\ge 23$) and notes Tier I refutes the classical $\\hbar=0$ mechanism rather than proving unconditional quantum-gravity cosmic censorship. |
| **P2** | Collatz Descent Door x Residue/Diophantine Obstructions | Independently executes the exact accelerated orbit of record holder `n_0 = 898696369947`: first descends below `n_0` at **odd step `m = 347`**, exact `S = 551` (`2^551 > 3^347` vs `2^548 < 3^346` at step `346`), exact mean valuation **`551/347`**, reaching `1` in `424` odd / `1136` raw steps; also certifies `n = 63728127` raw stopping time == **`949`**. Proves the elementary upper bound $S \\le 2m$ for any positive cycle and exhaustively checks all **`306`** valid valuation vectors for `m = 1..5`: ONLY trivial `x_0 = 1` cycles survive. Proves the exact 1-line integer fractional-moment contraction at $\\alpha=1/2$ (`12 < 16` $\\iff \\rho(1/2) < 1$) vs the exact critical threshold $\\rho(1) = 1$. |
| **P3** | Arikan Polar Bhattacharyya Martingale x Uniform RRNS | Zero-overlap exact `Fraction` audit of the Arikan channel recursion $Z^- = 2Z - Z^2, Z^+ = Z^2$ over `d = 1..6` (`64` synthetic channels) at $Z_0 \\in \\{1/2, 1/3\\}$: certifies exact **Martingale conservation** $\\mathbb{E}[Z^{(d)}] == Z_0$ at every depth, the exact **Variance Polarization Law** $\\operatorname{Var}(Z^{(d)}) - \\operatorname{Var}(Z^{(d-1)}) == \\mathbb{E}[Z^2(1-Z)^2] > 0$, and intermediate-channel collapse (`2/2 -> 20/64` and `2/2 -> 19/64`), contrasting polar sequential reliability concentration with uniform RRNS CRT error distance (`d_min = 3`). |
| **P4** | High-Mode Spectral Writes (Hard Saturation Wall) | Exact rational `8x8` Hadamard-block frame $R \\in O(8, \\mathbb{Q})$ ($R^T R = I_8$, `0` drift) + double-sided projectors $Q_L = I - P_{\\text{prot}}P_{\\text{prot}}^\\top$ (`5` protected bands, rank-`3` warehouse) and growing Key-Lock $Q_R = I - U_t U_t^\\top$ across `3` sequential write batches: certifies **`0` protected-band drift** AND **`0` prior-batch key leakage** (`3/3` batches) with nonzero target-batch write energy. **Saturation ceiling:** proves the strict hard capacity $\\sum_{t=0}^T r_t \\le d_{\\text{mlp}}$, yielding an exact **`408`** maximum zero-interference batches on a 30B-class reference dimension (`384 + 48 * 408 == 19968`). |
| **P5** | Latent Concept Model (Exact Softmax Gauge & Hierarchy Rank) | Sparse binary codebook $P \\in \\{0,1\\}^{6 \\times 9}$ (`6` concepts, `9` words): certifies adding an ungendered `person` jumps concept rank `5 -> 6` (breaking the `human = male + female` hierarchical dependence), the idempotent centering projector $H_V = I_V - \\frac{1}{V}\\mathbf{1}\\mathbf{1}^\\top$ (`rank = 8`) annihilates an arbitrary per-context softmax normalizer shift $\\mathbf{1}g^\\top$ yielding **exact `0` error** on $\\mathring{W}^\\top C == \\mathring{P}^\\top L$, and certifies exact zero-error parallelogram analogies (`king-man+woman-queen`, `boy-man+woman-girl`). |
| **P6** | Unified Projection & Dual-Gram Duality | Exact Pythagorean rational orthogonal rotation $R \\in O(6, \\mathbb{Q})$ (`(3/5,4/5)`, `(5/13,12/13)`, `(8/17,15/17)` blocks) proves **exact `0`-error invariance** of Word Gram $W^\\top W$, Context Gram $C^\\top C$, AND Softmax Dual-Gram Logits $(RW)^\\top(RC) = W^\\top C$ — unifying rigid rotation with the latent concept model — alongside idempotent rank complementarity `rank(P) + rank(I-P) = d`. |

## 3. Adversarial Traps (6/6 CAUGHT) & Honest Scope

- **`T1`:** Hubble `l=1` at $\\kappa=25$ restores $N_{\\mathrm{occ}} > 1$ (confirming `l >= 2` necessity), and inverting $m_e/m_P$ breaks $\\alpha_G$ by `> 10^{89}`.
- **`T2`:** Negative `2^S - 3^m` (`S=1,m=1`) generates the negative-integer cycle `x_0 = -1` (`-1 -> -2 -> -1`), while $\\alpha = 1$ hits $\\rho(1) = 1$.
- **`T3`:** Mutating the Arikan recursion $Z^- = 2Z - Z^2$ to $2Z$ breaks Martingale conservation and overflows `> 1`.
- **`T4`:** Unprojected Rank-1 LoRA creates nonzero protected-band drift, while full-rank Key-Lock saturation annihilates `100%` of new writes (`0`).
- **`T5`:** Dropping centering $H_V$ leaks an arbitrary normalizer gauge $\\mathbf{1}g^\\top$, and compressing `rank 5` into `d = 3` hits an exact algebraic rank wall.
- **`T6`:** An invertible non-orthogonal shear (`det = 1`, $M^\\top M \\ne I$) breaks Dual-Gram / softmax logit invariance, proving strict orthogonality $O(d)$ is required.
- **Honest scope:** Tier I refutes the classical $\\hbar=0$ vacuum mechanism without proving unconditional quantum-gravity cosmic censorship; the Collatz pillar certifies finite density/cycle obstructions while honestly leaving the global conjecture open.
