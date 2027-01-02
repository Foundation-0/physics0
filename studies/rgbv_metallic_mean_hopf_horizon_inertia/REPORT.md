# REPORT — RGBV Quadratic-Metric Unification, Metallic-Mean Crossings, and Horizon-Inertia Tomography

Executable oracle: `verify_rgbv_metallic_mihsc.py` (pure Python stdlib; exact arithmetic over Q(i), Q(√D), multivariate polynomials/rational functions over Q, and Fraction matrices; zero float literals, zero bare `assert` statements, WEIGHTS=0). Result: **PASS=13, FAIL=0, TRAPS=6/6**, 3-mode byte-identical stdout (`-I -B` / `-I -O -B` / `-I -B -W error`, all rc=0, stderr 0 B), stdout SHA-256 `07794a8bb3a903d21558183eaf71bed7c0fb3502f6d99dafe0d4852d426447ca`.

All identities below are verified exactly — on deterministic rational probes and/or symbolically — never numerically.

---

## 1. RGBV core identities (check C01)

For a spinor `(x, y) ∈ C^2` define the RGBV bilinears
`G = |x|²+|y|²`, `B = |x|²−|y|²`, `R = 2Re(x*y)`, `V = 2Im(x*y)`.

- **Null cone:** `R²+V²+B² = G²` — 8 exact Q(i) probes plus a symbolic identity in `Q[xr,xi,yr,yi]`.
- **Density matrix / Pauli:** `ρ = ψψ† = ½(G·I + R·σx + V·σy + B·σz)`; `det ρ = 0`, `tr ρ = G`, `ρ² = Gρ` on all probes.
- **Stokes / Bloch:** `S0² = S1²+S2²+S3²` for `(S0,S1,S2,S3) = (G,B,R,V)`; Hopf-domain probes (`G = 1`) land exactly on the unit Bloch sphere.
- **U(1) Hopf fiber invariance** under unit-modulus `λ ∈ {i, 3/5+4i/5, −1, 5/13+12i/13}`.
- **Real-slice quartics:** `R²+B² = G²`, `GB = x⁴−y⁴`, `x⁴+y⁴ = (G²+B²)/2`, and `R²+V² = 4|x|²|y|²` — probes plus symbolic `Q[x,y]`.

## 2. Exact SU(2)→SO(3), SL(2,C)→SO⁺(1,3), Jones↔Mueller (checks C02, C03)

- SU(2) probes satisfy `U†U = I`, `det U = 1`; the induced `Λ ∈ SO(3)` satisfies `ΛᵀΛ = I`, `det Λ = 1`; **homomorphism** `Λ(U₁U₂) = Λ(U₁)Λ(U₂)` on all 16 probe pairs; exact action on spinor probes.
- Unitary Jones matrices induce real Mueller matrices `M` with `MᵀηM = η` (`η = diag(1,−1,−1,−1)`, Stokes ordering `(G,B,R,V)`), with exact action consistency on probes.
- SL(2,C) probes (shears, boosts, products): `det = 1`; induced `Λ` satisfies `ΛᵀηΛ = η`, `det Λ = 1`, `Λ⁰₀ > 0`; exact action on the RGBV null cone. Exact boost pattern: `diag(t,1/t)` ↦ `cosh η = (t²+t⁻²)/2`, `sinh η = (t²−t⁻²)/2` on `(G,B)`, `(R,V)` fixed.

## 3. Exact Berry phase and quantum Fisher metric (check C04)

Stereographic coordinates `w = u+iv`, `D = 1+u²+v²`:

- Solid-angle 2-form coefficient `= 4/D²` exactly; Berry curvature `F = 2/D² = ½ ×` solid-angle form (rational-function arithmetic).
- QFI metric: `F_uu = F_vv = 4/D²`, `F_uv = 0` exactly.
- **Bargmann geodesic-triangle invariant** on exact vertices: pairwise `|⟨i|j⟩|² = (1+nᵢ·nⱼ)/2`; `|P|² = ∏(1+nᵢ·nⱼ)/2`; phase `tan(Ω/2) = n₁·(n₂×n₃)/(1+n₁·n₂+n₂·n₃+n₃·n₁) = 3/19` exactly, with sign flip under loop reversal.
- Ring QFI: `F_Q = 4uv/G² = (R²+V²)/G² = sin²θ_p` exactly.

## 4. Metallic-Mean Crossing Theorem (check C05)

Real slice `V = 0`. Intersecting `|RG| = s` with `|B| = s` gives, exactly in `Q[G,s]` modulo `δ² = sδ+1`:

`G⁴ − s²G² − s² = 0`  ⟹  `G² = s·δ_s`,  `r = (s·δ_s)^{1/4}`,  `|sin 2θ| = δ_s^{-1}`,  `|cos 2θ| = s/δ_s^{1/2}·…` (with `sin²2θ + cos²2θ = 1` exact),

where `δ_s = (s+√(s²+4))/2 = exp(arsinh(s/2))` is the s-th metallic mean (`δ² = sδ+1`, `δ − 1/δ = s`).

| s | δ_s | G² = s·δ_s | sin²2θ = 1/δ² | field |
|---|---|---|---|---|
| 1/√2 | √2 | 1 | 1/2 | Q(√2) |
| 1 | φ = (1+√5)/2 | φ | (3−√5)/2 | Q(√5) |
| 2 | 1+√2 (silver) | 2+2√2 | 3−2√2 | Q(√2) |
| 3 | (3+√13)/2 (bronze) | (9+3√13)/2 | (11−3√13)/2 | Q(√13) |

Row-specific exact facts: `tan²(π/8) = 3−2√2 = (√2−1)²`, `tan(3π/8) = √2+1`, and the 8-fold star at `G = 1` (s = 1/√2); `φ² = φ+1`, `1/φ = φ−1`, `r⁴ = φ` (s = 1); silver and bronze relations (s = 2, 3).

**Lamé audit (trap T2):** the identity `x⁴+y⁴ = (G²+B²)/2` holds, but at the crossings its value is **not** `s`: `3/4`, `(3+√5)/4`, `3+√2`, `(27+3√13)/4` for the four rows.

## 5. Full 4D complex Hopf lift and golden-latitude Berry solid angle (check C06)

With `V ≠ 0`, write `W² = R²+V²`. Crossings A (`G²W² = s²`, `B² = s²`) and B (`W² = s²`, `G²B² = s²`) both reduce to the **same quartic** `G² = s·δ_s`, with exact null-cone consistency and U(1)-invariant functionals.

- **Complementary latitudes:** `sin²θ_A = cos²θ_B = 1/δ²`, `cos²θ_A = sin²θ_B = s/δ` (exact per row, all four rows).
- Per-row exact Berry solid angles `Ω/(2π) = 1 − √(cos²θ)` and ring QFI `= sin²θ` (recorded in the payload).
- **Golden latitude (s = 1):** `cos²θ_A = 1/φ = φ−1`, `sin²θ_A = 1/φ² = 2−φ`, `Ω_A/(2π) = 1 − φ^{-1/2}`.
- **Mission formula audit (trap T4):** `Ω/(2π) = 1 − δ_s^{-1/2}` equals the exact `1 − √(s/δ_s)` **iff s = 1**; at s = 2, `s/δ = 2√2−2 ≠ √2−1 = 1/δ` exactly in Q(√2).
- Crossings A and B coincide **iff s² = 1/2** (exact elimination).

## 6. Higher-degree crossings `|G^k R| = s` (check C07)

- Derivation `G^{2k+2} − s²G^{2k} − s² = 0` (equivalently `w^{k+1} − s²w^k − s² = 0` for `w = G²`) for k = 1..4, exact in `Q[G,s]`.
- k = 1: metallic root `w = s·δ_s` exact modulo the relation; discriminant `s⁴+4s² = s²(s²+4)`.
- **k = 2, s = 1 — supergolden / Narayana cubic `w³ − w² − 1`:** discriminant **−31** exactly; irreducible over Q (rational root test); the Narayana recurrence companion matrix has char poly `x³ − x² − 1` exactly; discriminant not a rational square ⟹ **Galois group S₃**. For general s: `disc = −s⁴(4s⁴+27)` exactly, negative and non-square on rational probes s ∈ {1, 2, 3, 1/2, 5}.
- **k = 3, s = 1 — quartic `w⁴ − w³ − 1`:** discriminant **−283**; irreducible (linear + quadratic factor enumeration); depressed resolvent cubic `y³ − (3/4)y² + (67/16)y − 1/64` irreducible; `disc(quartic) = disc(resolvent)` exactly; **Galois group S₄**.

## 7. Convergence with shipped studies (check C08)

- **Hurwitz-Hopf (Foundation-0/physics0#58):** Cayley-Dickson norm multiplicativity `|xy|² = |x|²|y|²` holds exactly for n ∈ {1,2,4,8} (25 deterministic probe pairs each) and **fails at n = 16** (sedenions) — the exact dimension obstruction.
- **EightCurrent S³ tight frame (Moissanite-Labs/diffusion#17):** 8 unit currents in C² over Q(i) with `T T† = 4 I₂` exactly, plus the tight-frame identity `Σₖ|⟨cₖ,w⟩|² = 4|w|²` on exact probes.
- **ThermalGauge (p,q) law (diffusion#17):** for the traceless two-value spectrum `A = diag(q×p, −p×q)`, `N = p+q`: `tr A = 0`, `tr A² = Npq`, `tr A³ = Npq(q−p)` exactly on six (p,q) probes. The charge matrix `C = (tr A²/tr A³)A` is sqrt-free, scale-invariant (probes a ∈ {2, −3, 1/2}), orthogonally equivariant (exact Householder probe), and **fixed (C = A) iff q−p = 1**. SU(5) hypercharge `diag(−2,−2,−2,3,3)`: `tr² = tr³ = 30`, `C = A`.
- **CAR16 (diffusion#17):** `dim CAR(16 modes) = Σₖ C(16,k) = 2¹⁶ = 65536 = 256²` exactly; 2-mode Jordan-Wigner relations `{aᵢ,aⱼ†} = δᵢⱼI`, `{aᵢ,aⱼ} = 0` exact over Q.
- **Moreno 16D sedenion 4+8+4 projector (Foundation-0/math0#718):** exact rational orthogonal `Q` (three Householder reflections); `Pᵢ = QDᵢQᵀ` are mutually orthogonal idempotents with **ranks 4, 8, 4**, traces 4, 8, 4, and `P₁+P₂+P₃ = I₁₆`.

## 8. Physics tomography: MiHsC vs Hamiltonian vs Milgrom vs Balian-Bloch (check C09)

Dynamics: `μ(α)·a = g_N` with horizon ratio `α = a₀/a`, `v² = ra`, `g_N = GM/r²` (write `K = GM`). Every claim below is an exact polynomial / rational-function identity over Q.

| Model | μ(α) | slope at α=0 | deep-MOND (α≫1) | rotation curve | BTFR |
|---|---|---|---|---|---|
| MiHsC linear | `1−2α` | −2 | **negative for α > 1/2** (μ(1) = −1, μ(2) = −3) | unstable | — |
| Hamiltonian | `(1+α)^{-2}` | −2 | `μ ~ (a/a₀)²` ⟹ `a³ = g_N a₀²` | **`v⁶ = GM a₀² r` — rising, `v ~ r^{1/6}`** | **slope 6** (observed: 4) |
| Milgrom simple | `(1+α)^{-1}` | −1 | `a² = g_N a₀` | **`v⁴ = GM a₀` — flat** | slope 4 |
| Milgrom | `(1+2α)^{-1}` | **−2** | `a² = 2g_N a₀` | **`v⁴ = 2GM a₀` — flat** | slope 4 |
| Balian-Bloch 1D E₂ Bose (physics0#63) | `1−2α+(π²/9)α²+…` | −2 | exponential freeze-out | rising (spectral gap) | destroyed |

Exact witnesses:

- Hamiltonian values `μ(1/2) = 4/9`, `μ(1) = 1/4`; exact Taylor identity `(1+α)²·Σ_{k=0..4}(−1)^k(k+1)α^k = 1 + 6α⁵ + 5α⁶` (first-order coefficient −2 = MiHsC slope).
- Milgrom `(1+2α)^{-1}` Taylor: `(1+2α)·Σ_{k=0..3}(−2α)^k = 1 − 16α⁴` (slope −2 at α = 0).
- Exact BTFR identities: `(ra)³ − Ka₀²r = r³(a³−ga₀²) + a₀²r(gr²−K)`; `(ra)² − Ka₀ = r²(a²−ga₀) + a₀(gr²−K)`; `(ra)² − 2Ka₀ = r²(a²−2ga₀) + 2a₀(gr²−K)`. Under the respective deep-MOND leading balances these give `v⁶ = GM a₀² r` (Hamiltonian), `v⁴ = GM a₀` (Milgrom simple), `v⁴ = 2GM a₀` (Milgrom 1+2α) — with `r` cancelling exactly in the Milgrom cases.
- **Law-2b steelman (square-root-ratio rescue):** with `β = √(a₀/a)` and `μ = (1+β)^{-2}`, the relations `a = g(1+β)²`, `a₀ = aβ²`, `K = gr²` imply EXACTLY `a² − ga₀ = ga(1+2β)` and `(ra)²β² = Ka₀(β²+1+2β)`, i.e. **`v⁴ = GM a₀·(1 + (1+2β)/β²)`** — a flat leading term `GM a₀` with exact relative correction `(1+2β)/β² → 0`. The Hamiltonian `(1+α)^{-2}` form is therefore physically viable without violating flat rotation curves iff `α` is a square-root ratio (or a mode-density / partition-function factor rather than the horizon ratio itself).
- **Balian-Bloch Unruh comparison (Foundation-0/physics0#63):** the 1D modular-E₂ Bose cavity response `1 − 2α + (π²/9)α² + …` matches MiHsC and Hamiltonian to first order exactly (−2); its second-order coefficient `π²/9` is provably distinct from the Hamiltonian's 3 and MiHsC's 0 via Archimedes bounds `223/71 < π < 22/7` ⟹ `π²/9 ∈ (49729/45369, 484/441) ⊂ (1,2)`; dual-boundary-condition EM cavities cancel the linear surface term **exactly** (`−90K + 90K = 0` for the common curvature factor `K = ζ(3)/π²`); the deep-MOND tail is exponential (Boltzmann freeze-out), not a power law.
- **Cassini kill factors** (exact rational probes `α_C = 1/10⁴`, bound `ε = 1/10⁵`): MiHsC deviation `2α_C` ⟹ kill factor **20** (excluded); Hamiltonian deviation `1−(1+α_C)^{-2} = (2α_C+α_C²)/(1+α_C)²` ⟹ kill factor `2000100000/100020001 ≈ 20` (excluded); Balian-Bloch dual-BC leading deviation `< 15π α_C² < (330/7)α_C²` ⟹ kill factor `< 33/700` (survives; MiHsC/BB ratio > 400).
- **`(1 + cα^p)^{-q}` family classification (exact):** deep-MOND gives `v^{2(pq+1)} = GM·a₀^{pq}·c^q·r^{pq−1}`: **flat ⟺ p·q = 1**, and then the BTFR slope is exactly `2(pq+1) = 4`. Hamiltonian `(p,q,c) = (1,2,1)`: `pq = 2` ⟹ slope 6, `v ~ r^{1/6}`. Milgrom `(1,1,1)` and `(1,1,2)`: `pq = 1` ⟹ flat, slope 4, `v⁴ = c·GM a₀`. MiHsC linear is not a member of this power family.

## 9. SU(3) Gell-Mann analog and the exact cubic Casimir obstruction (check C10)

- Gell-Mann matrices `λ₁..λ₇` over Q(i) plus the rational rescaling `μ₈ = diag(1,1,−2) = √3·λ₈`: `tr(λ_aλ_b) = 2δ_ab`, `tr(λ_aμ₈) = 0`, `tr(μ₈²) = 6` — all exact.
- Rank-1 probes `ψ ∈ Q(i)³`: `det(ψψ†) = 0`, `tr ρ² = G²`, `tr ρ³ = G³`, the Gell-Mann decomposition `tr ρ² = G²/3 + Σ_{a≤7}n_a²/2 + n₈'²/6`, and the exact quadratic identity **`3Σ_{a≤7}n_a² + n₈'² = 4G²`**.
- **The obstruction separating SU(2) from SU(3):** for SU(2), `det ρ = (G²−R²−V²−B²)/4` — **quadratic** in the bilinears (this is the null cone; verified symbolically in `Q[d1,d2,u,v]` for a general Hermitian 2×2). For SU(3), `det ρ` is **genuinely cubic** (Newton: `det = (G³ − 3G·trρ² + 2trρ³)/6`) and is **not determined by the quadratic bilinears**: the exact witness pair `ρ_a = diag(1/2,1/2,0)`, `ρ_b = diag(2/3,1/6,1/6)` has equal `G = 1` and equal `tr ρ² = 1/2` but `det ρ_a = 0 ≠ 1/54 = det ρ_b`. The SU(2)-style cone claim `Σn_a² = G²` is false — rank-1 SU(3) probes give `Σn_a² = (4/3)G²` exactly (trap T5). The independent invariant that closes the system is the symmetric `d_abc` **cubic Casimir**.

## 10. Trap ledger (6/6 caught)

| Trap | Falsified claim | Exact witness |
|---|---|---|
| T1 | MiHsC inertia stays positive | `μ(1) = −1`, `μ(2) = −3`, `μ(1/2) = 0` |
| T2 | Lamé value equals `s` at crossings | `3/4`, `(3+√5)/4`, `3+√2`, `(27+3√13)/4` ≠ s |
| T3 | Hamiltonian `(1+α)^{-2}` gives flat curves | `v ~ r^{1/6}`, BTFR slope 6 ≠ 4 |
| T4 | `Ω/(2π) = 1−δ_s^{-1/2}` exact for all s | s = 2: `2√2−2 ≠ √2−1` in Q(√2) |
| T5 | SU(3) quadratic null cone `Σn_a² = G²` | `Σn_a² = (4/3)G²` |
| T6 | Balian-Bloch ≡ Hamiltonian to second order | `π²/9 < 484/441 < 3` (Archimedes) |

## 11. Verification metadata

- Checks: C01 RGBV core, C02 SU(2)/Jones/Mueller, C03 SL(2,C)/Lorentz, C04 Berry/QFI, C05 metallic table, C06 4D Hopf lift, C07 higher-degree Galois, C08 convergence, C09 physics tomography, C10 SU(3) obstruction, plus 3 AST self-scan checks = **13 PASS, 0 FAIL**.
- Traps: **6/6 caught** (ledger above).
- AST self-scan (reported in payload): 0 float literals, 0 bare `assert`, 0 non-stdlib imports.
- 3-mode replay (`-I -B`, `-I -O -B`, `-I -B -W error`): all rc=0, stderr 0 B, byte-identical stdout SHA-256 `07794a8bb3a903d21558183eaf71bed7c0fb3502f6d99dafe0d4852d426447ca`; script SHA-256 `8ce93f76db19391d8e79fc2d7949a693aeee4d369730ccb6e04f03f43af405c0`.
