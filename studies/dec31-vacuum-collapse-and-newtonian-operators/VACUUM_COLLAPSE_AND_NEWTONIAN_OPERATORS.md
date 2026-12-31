# Vacuum Collapse and Newtonian Operators: Exact Bare-Operator Study

**Scope.** Eleven manuscripts: six on vacuum gravitational collapse (papers I through VI)
and five on Newtonian explosions and computation (papers I through V). Every paper:line
citation below was re-verified directly against the staged `.tex` sources on December 31.

**Epistemic boundary (strict `NO_FORCED_LINK`).** The two families have **no staged
proof trees** in this checkout; their global headline claims (failure of cosmic
censorship, Newtonian Chaitin-Ω survival) are **unverified manuscript assertions**.
Everything certified here is a **finite exact algebraic fact** (integer/`Fraction`
arithmetic) extracted from the manuscripts' bare operators. No finite check implies
any PDE/GR/global-analytic or computability-theoretic conclusion. Companion verifier:
`verify_vacuum_collapse_and_newtonian_operators.py` (pure stdlib `int`/`Fraction`, zero
floats in exact checks, zero bare `assert`s, 3-mode byte-identical parity, `0 B` stderr).

---

## 1. Vacuum Gravitational Collapse (papers I to VI)

### 1.1 Zero-jet restorer `h(t) = (4t⁴ − t¹⁶)/3`: real basin vs `Z₂` basin inversion (paper I)

- **Source.** Paper I:2527-2529 (staged manuscript source): the
  "restoring polynomial" `Φ(z) = (4/3)|z|⁴ − (1/3)|z|¹⁶`; "It fixes both 0 and 1 and its
  real derivative vanishes at both." Real-scalar form `h(t) = (4t⁴ − t¹⁶)/3`. Context
  Paper I:2510-2514: four packets meet with phase signs `(+,+,−,−)` to synthesize profiles
  (quartic resonance), and the restorer regenerates digit spectra.
- **Exact zero-jet structure (verified).** `h(0)=0, h(1)=1, h′(0)=h′(1)=0, h″(1)=−64`;
  `(t²−t)² ∣ (h(t)²−h(t))` over `ℚ` (order-4 zero at 0, order-2 at 1). Same structure for
  the Navier-Stokes restorer `f(t) = 3t²−2t³` (Navier-Stokes I:611-620): `f(t)−1 = −(t−1)²(2t+1)`
  exactly, and `4t³−6t²+1 = (2t−1)(2t²−2t−1)` exactly.
- **Real basins invert vs 2-adic basins (verified exactly).**
  - Over `ℝ`: `f`′s connected immediate basin of 1 is `(1/2, (1+√3)/2)`; width `√3/2`
    (boundary = repelling fixed point `1/2`, `f′(1/2)=3/2>1`, and the decreasing-branch
    preimage `f((1+√3)/2)=1/2`; remote preimages exist: `f(−1/2)=1`, `f(3/2)=0`,
    `f(7/5)=49/125<1/2`). `h`′s basin is certifiably narrow: its left boundary `t_L` is the
    unique root of `g(t)=4t³−t¹⁵−3` in `(0,1)` with `g(961/1000)<0<g(962/1000)`, and its
    right boundary `t_R` (where `h(t_R)=t_L`, `h` decreasing on `(1,∞)`) satisfies
    `h(10319/10000) < 9611/10000 < t_L` and `g(9611/10000)<0`, giving
    `width(h) < 177/2500 = 0.0708`. Exact squared comparison
    `(61·177/12500)² = 116495609/156250000 < 3/4` certifies
    **width ratio > 12.2** (i.e. `h`′s real basin is >12.2× narrower than `f`′s).
    Even mirror: `h(−1)=1`.
  - Over `Z₂`: `h` **beats** `f`. Exact valuations (integer arithmetic, `3` odd so
    division by 3 is valuation-neutral): `v₂(h(2^k)) = 4k+2` vs `v₂(f(2^k)) = 2k`
    (quartic vs quadratic gain at `2^k`); and for `k ≥ 2`,
    `v₂(h(1−2^k)−1) = 2k+5` vs `v₂(f(1−2^k)−1) = 2k`; **+5 extra bits per step** at
    `1−2^k`. Verified for `k = 1..7`.
- **Skew-projector blind spot (verified exactly).** `P_s = [[1,s],[0,0]]` is idempotent
  (`P_s² = P_s`), so `f(P_s) = 3P_s−2P_s = P_s` and `h(P_s) = (4P_s−P_s)/3 = P_s` for
  **arbitrarily large `s`**: zero-jet scalar restorers square diagonal-block eigenvalue
  defects only; cross-block projector tilt (`DF_P(H) = PH(I−P)+(I−P)HP`) is invisible to
  them. **Kill gate:** useless as a matrix-basis stabilizer without an explicit
  metric/orthogonality constraint.
- **Sturm root-count closure (F5, closed post-seal).** An exact Sturm-theorem module
  (squarefree part via `gcd(p,p′)` over `ℚ`, Sturm sequence `s_{i+1} = −rem(s_{i−1},s_i)`,
  sign-variation root counting in `(a,b]`, with machinery self-tests) certifies the full
  basin logic: `g(t) = 4t³−t¹⁵−3` is squarefree over `ℚ` with **exactly 2 distinct roots
  in `(0,1]`** (`t_L` and `1`), `t_L` uniquely localized in `(961/1000, 962/1000)`, no
  roots in `(962/1000, 1)` or `(1,2]`, `g` strictly decreasing on `[1,∞)`; the fixed-point
  polynomial `F(t) = h(t)−t = t·g(t)/3` is squarefree with **exactly 3 roots in `[0,1]`**
  (`{0, t_L, 1}`); `h′` (squarefree part) has no roots in `(0,1)` or `(1,2]`, so `h` is
  strictly increasing on `(0,1)` and strictly decreasing on `(1,∞)`. Chain: `h` maps
  `(t_L,1)` into itself, `h(t) > t` there, iterates converge to the only fixed point in
  `(t_L,1]`, namely `1`. The immediate-basin claim is now fully machine-certified.

### 1.2 Wave-focused stabilization scaling `K·a⁴ = 1` at vanishing power (paper IV)

- **Source.** Paper IV:119-139: "the power of a wave of amplitude `a` is of order `a²`. The
  first contribution to the angular distribution of outgoing power that detects the
  relative delays is of order `a⁴`. Differentiating this contribution with respect to a
  delay brings down the carrier frequency `K`. At `a = K^{-1/4}` the power tends to zero
  and the derivative has size one."
- **Exact scaling (verified).** For `K = 2^{4m}`, `a = 2^{−m}` (`m = 1..8`, exact
  `Fraction`): background power `a² = K^{-1/2} = 2^{−2m} → 0` (strictly decreasing),
  delay-sensitive output `a⁴ = K^{-1} → 0`, yet delay **derivative** `K·a⁴ = 1` exactly;
  order-one sensitivity at vanishing baseline power. This is the vacuum GR analogue of the
  unstable-mode primitive-norm suppression of Navier-Stokes III (order-one derivative at small
  baseline output, different mechanism).
- **Decay pays one derivative once (verified structurally).** Paper IV:220-223:
  `‖δa(nP)‖_{X^{s+2}} ≤ C·e^{−γnP}·‖δa(0)‖_{X^{s+3}}`, and Paper IV:240-241: "The loss on the
  right of the decay estimate is incurred just once, independently of the number of
  echoes." Exact geometric bound: per-echo factor `e^{−γP} = 1/2` gives
  `Σ_n (1/2)ⁿ = 2` exactly, uniform in `n`, derivative loss `X^{s+3}→X^{s+2}` charged once.

### 1.3 Phase-shift sign selection via `π/4` pair rotation (paper IV)

- **Source.** Paper IV:495-515 (`sec:sign`, eq `sign-kernel`): "in aligned axes,
  `∂²_{b₁}∂²_{b₂} log|b| = 6cos(4φ)/|b|⁴`, `b = |b|(cosφ, sinφ) ≠ 0`. Rotating the
  separation by `π/4` reverses the sign. Thus a pair of same-sign responses can have
  arbitrarily large transfer of either sign before contact."
- **Exact verification (bivariate rational-function engine over `ℚ`).** With
  `s = b₁²+b₂²`, `L = ½log s`: differentiating via the exact rule `d log u = du/u` gives
  `∂⁴L/∂b₁²∂b₂² = 6(b₁⁴−6b₁²b₂²+b₂⁴)/s⁴`; checked as a **polynomial identity** after
  cross-multiplication (this is `6cos(4φ)/|b|⁴` since
  `cos4φ = (b₁⁴−6b₁²b₂²+b₂⁴)/s²`). Under the `√2`-scaled `π/4` rotation
  `(b₁,b₂) ↦ (b₁−b₂, b₁+b₂)`: numerator maps to `−4·(b₁⁴−6b₁²b₂²+b₂⁴)` and `s ↦ 2s`
  (exact polynomial identities), so `kernel(b′) = −kernel(b)/4`; with homogeneity
  `kernel(λb) = λ^{−4}kernel(b)` (verified at rational `λ, b`), the true rotation
  `b′/√2` gives `kernel = −kernel(b)` **exactly**. Sign selection by pair rotation is
  exact algebra, not numerics.

### 1.4 Horizon formation vs null-infinity concealment decoupling `B < C` (paper VI)

- **Source.** Paper VI:137-147 (abstract), 150-160 (intro), 224-270 (`thm:phase`): varying a
  late incoming Bondi news pulse strength `b` **while keeping the near-singularity
  spacetime strictly isometric** ("At fixed `s` the developments agree isometrically on an
  open region containing the tails of both emitters") produces **two interior thresholds
  `B < C`**, continuous in the remaining coordinates:
  1. `b ≤ B`: every event visible; `b > B`: black region has interior; for `B < b < C`
     horizon sections have finite area **tending to infinity** in every smooth Cauchy
     temporal foliation.
  2. `b < C`: every generator of `ℐ⁺` has finite last Bondi time; `b ≥ C`: `ℐ⁺` complete
     (exterior settles to subextremal Kerr).
  3. `b ≤ C`: light from every event of either emitter reaches **every** generator of `ℐ⁺`
     (at `b = C` first arrivals tend to infinite Bondi time uniformly over the sky. The
     emitter is still visible across the whole sky!); `b > C`: both tails hidden,
     `|K|` bounded on the whole visible region, strictly future-trapped spheres form.
  Also: for `b ≤ B` and just above, **no closed immersed weakly future-trapped surface**
  anywhere, and every timelike geodesic is future incomplete.
- **Exact regime logic (verified).** With model thresholds `B = 2/5 < C = 3/5` (strict
  `B < C` checked): the five regimes `b≤B, b=B, B<b<C, b=C, b>C` are pairwise distinct;
  `horizon_formed(b) := (b > B)` and `concealed(b) := (b > C)` are **distinct predicates**,
  and at `b = 1/2`: horizon formed, emitter visible, `ℐ⁺` incomplete; at `b = C`: `ℐ⁺`
  complete yet emitter visible. **Trapping/horizon formation certifies nothing about
  concealment**. The two observer-inversion thresholds are mathematically independent.
  **Kill gate / `NO_FORCED_LINK`:** the toy regime model certifies the decoupling logic
  only, not 4D vacuum Einstein global existence.

### 1.5 Supporting mechanisms (papers II, III, V)

- **Paper II:89-101** (abstract): a physical test for completeness of `ℐ⁺`; near a last cut,
  limiting affine lengths of transverse light rays measure the remaining Bondi time up to
  normalization, "even at a continuous conformal boundary"; stability of past causal
  geodesic completeness through a prescribed outgoing cut. (Completeness measured through
  a *last cut* is distinct from focusing. Keep separate per the source key.)
- **Paper III:107-122, 155-180**: between caustics the missing null Ricci curvature reappears
  in the **mean-squared shear** along each ray; Raychaudhuri
  `dϑ/dλ = −½ϑ² − |σ|² − Ric(V,V)`; high-frequency vacuum waves mimic a massless Vlasov
  gas with `(1/h^{1−δ})∫|σ_h|² → |σ|² + Ric_g(V,V)`. **Exact check:** the vacuum
  no-shear ODE `dϑ/dλ = −ϑ²/2` has the exact rational solution
  `ϑ(λ) = 2ϑ₀/(2+ϑ₀λ)` (verified as a rational-function identity), blowing up at
  `λ* = −2/ϑ₀` for `ϑ₀ < 0`. Since `−½ϑ²−|σ|² ≤ −½ϑ²`, shear only hastens focusing.
- **Paper V (intro, `ch:results`)**: Kretschmann scalar `K = 8(|E|²−|B|²)` takes ever larger
  values of **both signs** and vanishes infinitely often; the measurable growth exponent
  `log Y / log(1/D(Y)) → ν` with `ν > 2` constant on a whole **open set** of initial data
  (stable discretely self-similar attractors, dense blowup exponents). **Exact checks:**
  `K` sign-indefiniteness on rational `E,B` (both signs exhibited); the exponent law on the
  model `D(Y) = Y^{−1/ν}` gives ratio exactly `ν` at `Y = 2^{νk}` (`ν = 5/2`, `k = 1..8`).

---

## 2. Newtonian Explosions and Computation (papers I to V)

**Central bifurcation vs the vacuum GR family:** the Newtonian family is **strictly symplectic**; Liouville's
theorem (`det DF = 1`) forbids contraction, so it replaces contracting restoration with
**reversible clean-scratch computation and exact volume accounting**. Dissipative maps
embed only via **cotangent lifts** `S_R = diag(R, R^{−T}) ∈ Sp(2d)`, paying
`det(R^{−T}) = (det R)^{−1}` in conjugate expansion (verified exactly: `det S_R = 1`,
`S_Rᵀ J S_R = J` for `R = diag(1/2, 1)`, contraction `½` in `q` paid by expansion `2` in `p`).

### 2.1 Symplectic Liouville cell permutation + clean-scratch XOR (Newtonian III)

- **Cell permutation.** Newtonian tidal III:110-132 (`thm:summary`): for `N ≥ d+2` masses in
  `d = 2,3`, a forward passage realizes `(b,k,ξ) ↦ (b, π_{A(b)}(k), ξ)` on its success set
  with **exact cell index** and `O(L^{−P})` base/offset error; "the map is injective and
  preserves section flux on every regular joint level"; any Borel union loses at most
  `O(L^{−P})` flux. **Exact checks:** exhaustive bijection of the cell map on finite
  enumerated sets (base `b` and offset `ξ` preserved exactly; image set size = domain size;
  equal-volume cell permutation preserves total section volume exactly as a `Fraction` sum).
- **Clean-scratch XOR.** Newtonian tidal III:3898-3911 (`CB:query`): on inputs where the machine
  returns a bit `f` within budget, a reversible circuit performs
  `(x, b, 0) ↦ (x, b⊕f(x), 0)`. "The circuit is a permutation on all strings, but the
  specified behavior requires clean scratch. It says nothing about recovering an arbitrary
  original scratch string."
- **Strictly weaker than dirty-word catalytic restoration (verified exactly).**
  (a) On clean inputs the XOR map is an exhaustive bijection restoring scratch to `0`.
  (b) The clean-contract-satisfying bijection
  `U(x,b,s₁,s₂) = (x, b⊕x, s₁, s₂⊕s₁)` **corrupts dirty scratch**:
  `U(0,0,1,0) = (0,0,1,1)`. Output scratch `≠` input scratch, while the clean contract
  (which only constrains `s = 0` inputs) is fully satisfied. Hence clean-scratch XOR
  certificates do **not** authorize arbitrary borrowed/dirty registers. The catalytic
  space hierarchy is strict.
- **Symplectic approximation (Newtonian II:98-126, `thm:finite`):** one charted common
  positive iterate `Rⁿ` of a regularized three-body return approximates prescribed smooth
  symplectic embeddings `g_a` on finitely many disjoint closed balls in `C^k`, at fixed
  negative energy, `d = 2,3`, arbitrarily small nonzero angular momentum; the pulled-back
  section form is a positive constant times the standard symplectic form (volume-preserving
  by construction, consistent with the Liouville split).

### 2.2 Prony-Hankel Vandermonde determinant, `p`-adic Smith splitting, `2^s` reflections (Newtonian III)

- **Source.** Newtonian tidal III:408-464 (`CI:prony` + proof): moments `M_m(t) = Σᵢ wᵢ(bᵢ+tvᵢ)ᵐ
  (1+2aᵢt+d*,ᵢt²)^{−m−1/2}`; at zero, sums of powers of the nodes. The square Hankel
  matrix `H_{kl} = M_{2+k+l}(0)` **factors exactly** as
  `H = V·diag(wᵢbᵢ²)·Vᵀ` with `V_{ki} = bᵢ^k` (Vandermonde).
- **Determinant (verified exactly, fraction-free Bareiss).**
  `det H = (Πᵢ wᵢbᵢ²)·Π_{i<j}(b_j−b_i)²`, checked against exact integer determinant
  computation on 40 deterministic configurations (`n = 2..5` distinct nonzero integer
  nodes, positive integer weights), plus the factorization identity itself.
- **`p`-adic Smith splitting at identical determinant valuation (verified exactly).**
  Over `Z/p^w` (odd `p`, `k ≥ 1`, `w > 2k`), nodes `(1, 1+p^k)`:
  `det H = w₁w₂(1+p^k)²p^{2k}` always has `v_p = 2k`, but the **Smith profile splits by
  weights**: weights `(1,1)` give an entry that is a unit mod `p` → SNF exponents
  `(0, 2k)` → guaranteed `w−2k` digits; weights `(1, p^k−1)` make **every entry**
  `≡ 0 (mod p^k)` → exponents `(k, k)` → guaranteed `w−k` digits (**+k full digits**).
  Both systems have fiber size `p^{2k}`. Verified for `p ∈ {3,5,7}`, `k ∈ {1,2,3}` via
  exact integer SNF (`d₁ = gcd(entries)`, `d₂ = |det|/d₁`). **A determinant counts lost
  digits but need not give the worst precision.**
- **`2^s` out-of-plane equatorial reflection symmetry (verified exactly).** Newtonian
  tidal III:418 (`CI:prony`(ii)): in space the data determine positions/velocities/masses "up to
  permutation and **independent reflection of each path** in the observation plane";
  III:231: "The only ambiguity at a labeled site is reflection of the path in the equator";
  III:239, 566: a prescribed **sign** of the transverse velocity component along the pole
  (with quantitative lower bound) removes the ambiguity. **Exact check:** with rational 3D
  configurations (`|Xᵢ|²` perfect squares so all observables are rational), flipping
  `zᵢ → −zᵢ, u_{z,i} → −u_{z,i}` for any subset of the `s` active (out-of-plane) sources
  leaves **all** observables (projected nodes `ΠXᵢ/|Xᵢ|²`, weights `βᵢ/√rᵢ`, planar
  velocities) **bit-identical** while producing `2^s` distinct full configurations
  (exhaustive: `s = 1,2,3` → `2, 4, 8`); in-plane sources are fixed by reflection.
  **Kill gate:** killed without an explicit polar sign lower bound.

### 2.3 N-body phase-volume flux threshold (Newtonian I) + algorithmic-randomness halting readout boundary (Newtonian IV, V)

- **Flux table.** Newtonian sharp I:290-303: transfer flux per unit time across a transverse section:
  **Five, plane:** `r²/V²`, speed at constant flux `r`; **Five, space:** `r/V⁶`, speed
  `r^{1/6}`; **Six, space:** `r⁴/V³`, speed `r^{4/3}`. "In space the fifth and sixth bodies
  put the speed on opposite sides of the scale `V=r`." **Exact checks:** speed exponent =
  (r-exponent)/(V-exponent) as `Fraction`: `2/2 = 1`, `1/6`, `4/3`, with
  `1/6 < 1 < 4/3` exactly (opposite sides of exponent 1). Six-body example (`r = V^{4/5}`):
  flux exponent `4·(4/5)−3 = 1/5 > 0` (available flux **grows**), time per flight
  `V^{−1/5}`, diameter `∝ (time)^{−4} = V^{4/5} = r`, superhyperbolic escape with
  positive phase volume. Newtonian semiclassical V:157-167: the two limiting answers differ at every
  `t > 0` **precisely when there are at least six bodies**; five suffice for scaled
  escape on every time scale; with four or fewer both laws can be asymptotically tight.
- **Halting readout boundary.** Newtonian universal IV:121-159 (`1:output`): gravity constant and
  total mass one; oracle `R` = mass-ratio bits; reading at computable `t > 0` gives **no
  output if `T₊ ≤ t`** (matched null), otherwise decode one Cartesian coordinate `z`:
  `|z| < 4` → empty word; band `2^{2^j} ≤ |z| < 2^{2^{j+1}}` (`j ≥ 1`) → word number
  `ν₂(j)` in zero-based length-lexicographic order. **(i)** Through five bodies: almost
  surely an output, law computable in total variation in `R`. **(ii)** Six or more:
  `μ{output w} = Σ_{p: U^R(p)=w} 2^{−|p|}` for an experiment-dependent universal
  prefix-free machine. Newtonian universal IV:188-212 (`1:omega`): survival
  `μ{T₊>t} = Ω_U^R`, Martin-Löf random relative to `R`, with `R ⊕ Ω_U^R ≡_T R′`.
  **Exact checks:** band boundaries and `ν₂(j)` for `j = 1..12`; the paper's own figure
  table (`j = 1..8` → words `ε, 0, ε, 1, ε, 0, ε, 00`); reading `z = −16` → band `j = 2` →
  word `0` (caption-verified); `|z| < 4` → empty word; **matched nulls:** "no output"
  (`T₊ ≤ t`) is distinct from the empty-word output; every word occurs in arbitrarily
  distant bands (`ν₂(2ⁿ(2m+1)) = n` exactly, `m` arbitrary); Kraft inequality exact on an
  explicit prefix-free set (`{0, 10, 110, 1110, 1111}`: `½+¼+⅛+1/16+1/16 = 1`) and
  violated by `{ε, 0}` (`1 + ½ > 1`); the `N = 5 / N = 6` regime boundary is exactly at
  six bodies.
- **Remaining-mass domination is the load-bearing inequality** (Newtonian universal IV:1447-1458):
  universality of the output law needs **both** `P ≥ cM` **and**
  `P − P_m ≥ c(M − M_m)`. **Exact counterexample (verified):** `M_m = Σ_{k≤m} 4^{−k} → 1/3`,
  `P_m = ½ − 8^{−m} → ½` satisfies pointwise `P_m ≥ ½·M_m` for all `m` (checked `m = 1..12`
  exactly) yet `(P−P_m)/(M−M_m) = 3·2^{−m} → 0`. Remaining-mass domination fails,
  universality is destroyed, and the limit is a computable rational (`½`), not `Ω`.
  Newtonian semiclassical V:165-183: for six equal masses with Gaussian data each bounded rational
  detector box has a computable limiting probability, yet **no algorithm** sizes a window
  capturing the surviving mass within `2^{−k}` for arbitrary `k` (else survival would be
  computable). **Kill gate / `NO_FORCED_LINK`:** pointwise domination alone, approximate
  gates, or positive-measure breakdown do not supply the remaining-mass bound; no threshold
  transfers to fluid constructions or recurrent networks.

---

## 3. Unified bare-operator table (vacuum GR vs Newtonian)

| Mechanism | Vacuum GR | Newtonian | Exact certificate |
|---|---|---|---|
| Signal extraction | delay-sensitive `a⁴` output, derivative `Ka⁴ = 1` at `a² = K^{−1/2} → 0` (IV:119-139) | top-harmonic Prony moments `M_m = Σwᵢbᵢᵐ`, nonlinear products confined to frequency `≤ m−1` (III:408-464) | `Ka⁴ = 1` exact; `det H` closed form exact |
| Remote action | focused waves mimic Vlasov dust via mean-squared shear (III:155-180) | measured cell permutation `(b,k,ξ)↦(b,π_{A(b)}(k),ξ)` (III:110-132) | bijection + flux preservation exhaustive |
| Error suppression | **contracting** zero-jet restorer `h(t) = (4t⁴−t¹⁶)/3` (I:2527-2529); `e^{−γnP}` decay paying 1 derivative once (IV:220-241) | **reversible** clean-scratch XOR `(x,b,0)↦(x,b⊕f(x),0)` (III:3898-3911); Liouville forbids contraction | zero-jet divisibility exact; clean-vs-dirty strictness exact |
| Sign/phase selection | `π/4` pair rotation flips `6cos4φ/|b|⁴` (IV:495-515) | polar sign bound kills `2^s` equatorial reflections (III:231-239, 418) | polynomial-identity sign flip exact; `2^s` count exhaustive |
| Observable wall | two thresholds `B < C`: horizon ≠ concealment (VI:224-270) | `N = 5` computable vs `N = 6` universal `Ω_U^R` (IV:121-212); remaining-mass domination (IV:1447-1458) | regime logic exact; `3·2^{−m} → 0` counterexample exact |

**Structural split:** The vacuum GR family exploits non-conservative (radiative) contraction to build open
basins and suppress noise; the Newtonian family is volume-preserving and achieves only positive phase
volume with reversible computation. Dissipative 2-mode operators enter only through
cotangent lifts that pay conjugate expansion.

## 4. Verification receipt

- Script: `verify_vacuum_collapse_and_newtonian_operators.py`: pure Python stdlib, `int`/`Fraction` only,
  zero floats in exact checks, zero bare `assert`s, `sys.dont_write_bytecode = True`.
- 3-mode execution (`python3 -I -B`, `python3 -I -O -B`, `python3 -I -B -W error`):
  **byte-identical stdout** across all 3 modes (SHA-256
  `4aec3fae521c5648d98939f4a580bad9e38c88cbc4abd52a61d3ca857c8905c7`), **`0 B` stderr**
  in all modes, exit code 0, no `__pycache__` created.
- **170/170 exact checks pass** across 9 suites:
  `S1_ZEROJET` 40 (Paper I restorer: zero-jet fixed points/derivatives, `(t²−t)² ∣ F²−F`
  divisibility, factorization identities, real-basin width ratio > 12.2 via exact squared
  rational comparison, `Z₂` valuations `4k+2` vs `2k` and `2k+5` vs `2k`, skew-projector
  blind spot), `S1B_STURM` 28 (F5 closure: Sturm machinery self-tests; `g` squarefree with
  exactly 2 roots in `(0,1]`; `t_L` uniquely in `(961/1000,962/1000)`; fixed points of `h`
  in `[0,1]` exactly `{0,t_L,1}`; `h` monotone on `(0,1)` and `(1,∞)`; full immediate-basin
  chain), `S2_WAVESCALE` 7 (Paper IV `Ka⁴=1`, `a²=K^{−1/2}` monotone → 0, geometric
  decay uniform in echoes, derivative loss = 1 charged once), `S3_SIGNKERNEL` 7 (Paper IV
  kernel re-derived as an exact bivariate rational-function identity via the `d log u =
  du/u` rule, `π/4` sign reversal as polynomial identity + homogeneity, rational spot
  checks), `S4_BC_THRESHOLDS` 13 (Paper VI five distinct regimes, horizon ≠ concealment
  predicates, matched null at `b ≤ B`), `S5_CELLPERM` 21 (Newtonian III cell-map bijection on
  72 cells with exact base/offset preservation and rational flux preservation, clean-XOR
  bijection + dirty-scratch corruption `U(0,0,1,0)=(0,0,1,1)`, cotangent lift
  `det S_R = 1`, `S_RᵀJS_R = J`, `det R · det R^{−T} = 1`), `S6_PRONY` 18 (Hankel
  determinant closed form on 40 configs + factorization, Smith split `(0,2k)` vs `(k,k)`
  at identical `v_p(det)=2k` for `p∈{3,5,7}, k∈{1,2,3}`, fiber size `p^{2k}`, digit gap
  exactly `k`, `2^s` reflection counts 2/4/8 with bit-identical observables),
  `S7_THRESHOLD_DECODER` 29 (flux speed exponents `1, 1/6, 4/3` with `1/6 < 1 < 4/3`,
  six-body exponent arithmetic, `ν₂` decoder vs the paper's own figure table, `z=−16 →
  "0"`, matched null no-output ≠ empty word, Kraft exact, `N=5/6` boundary, remaining-mass
  counterexample `3·2^{−m}`), `S8_GR_SUPP` 7 (Raychaudhuri exact rational solution +
  caustic at `λ*=−2/ϑ₀`, shear hastens focusing, Kretschmann both signs, exponent law
  `ν=5/2` exact).
- Every suite prints explicit `NO_FORCED_LINK` boundary lines; matched nulls are checked
  as first-class cases (no-output vs empty word; `b ≤ B` no trapped surface; `T₊ ≤ t`).
- SHA-256: script `d721a5ea8e2a7d97698c4cbba310f0e456488d724bf643e3b64fad6830760590`;
  verifier stdout (all 3 modes) `4aec3fae521c5648d98939f4a580bad9e38c88cbc4abd52a61d3ca857c8905c7`.
