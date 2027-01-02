# Modular $E_4$ / Balian–Bloch / Dedekind-$\eta$ Unruh Cavity Classification & Co-Adaptive PDE Meta-Rubric Discovery

Two self-contained, CPU-only result bundles (`WEIGHTS=0`, zero GPU execution):

1. **Unruh cavity classification (Siege B2, `LPI-523`):** exact Geometry × Boundary-Condition × Spin classification of thermal Unruh radiation ratios $R_\Omega(\alpha) = U_{\mathrm{th}}(\beta)/U_{\mathrm{bulk}}(\beta)$ via Mellin–Barnes / Seeley–DeWitt heat-kernel residues, modular $E_4$ / Dedekind-$\eta$ identities, direct spherical-Bessel mode summation, and a Cassini + SPARC double-lock falsification test. The $2\times$ Mellin Jacobian factor is load-bearing: the exact $\alpha^4\ln\alpha$ log-anomaly coefficients are $+\frac{512}{7}$ (PEC/PMC EM on $B^3$) and $+\frac{1280}{49}$ (MIT-Bag Weyl), not their halves.
2. **Co-Adaptive PDE Meta-Rubric Discovery (`Option C` / `LPI-524`):** regime-classified verdict (`BREAKTHROUGH` in Regime I, `WALL_PROVEN` in Regimes II-A, II-B, III) for co-adaptive rubrics curing frozen-rubric Goodhart collapse (`arXiv:2612.49083` Sec. 6), including a live 256-mode 1D gCLM Padé $[1/2]$ blowup pole law and exact `Fraction` Unified VG-Gap Theorems.

**Scope boundary:** only first-party mathematical verifiers and manuscripts are included. No OpenWave third-party draft files are included (OpenWave remains strictly offline), and no external repository is modified.

---

## 1. Headline Result A — Geometry × BC × Spin Classification of $R_\Omega(\alpha)$

For $B^3(R)$, $\Theta = 2R$ and $\xi = 4\pi\alpha$; for cube/torus, $\Theta = L$ and $\tau = 2\pi\alpha$. Surface coefficients are in units of $\alpha$, curvature/edge in $\alpha^2$, corner/zero-mode in $\alpha^3$, and log-anomaly in $\alpha^4\ln\alpha$. $S = 90\zeta(3)/\pi^2 \approx 10.96144454$.

| Geometry & BC | Spin / $g_s$ | $\alpha^1$ (surface) | $\alpha^2$ (curv.) | $\alpha^3$ (corner) | $\alpha^4\ln\alpha$ (log anom.) | Deep-MOND tail / verdict |
|---|---|---|---|---|---|---|
| 1D interval ($E_2$ modular) | 1D Bose | $-2\alpha$ (or $+6$ full N) | $+\pi^2/9\,\alpha^2$ | $0$ | $0$ | $O(\alpha^2 e^{-h})$ |
| 3D 1-index radial ($E_4$, Renda) | 1-idx | $0$ | $0$ | $0$ | $0$ | $O(\alpha^4 e^{-h})$ |
| Periodic torus $T^3_L$ | Scalar / EM ($n=0$ gap) | $0$ | $0$ | $-240\pi\,\alpha^3$ | $0$ | $+240 Z_3(4)\alpha^4$; exp. $O(\alpha^4 e^{-4\pi^2\alpha})$ |
| PEC parallel plates $[0,L]\times\mathbb{R}^2$ | EM ($2$) | $0$ (BB) | $0$ | $0$ | $0$ | $+\frac{30\zeta(3)}{\pi^2}\alpha \to +\infty$ (`TM_0` gapless, wrong sign) |
| Cube $[0,L]^3$ Dirichlet | Scalar ($1$) | $-S\,\alpha$ | $+15\pi\,\alpha^2$ | $-30\pi\,\alpha^3$ | $0$ | exp. $O(\alpha^4 e^{-2\pi^2\sqrt{3}\alpha})$ |
| Cube $[0,L]^3$ Neumann ($k>0$) | Scalar ($1$) | $+S\,\alpha$ | $+15\pi\,\alpha^2$ | $-210\pi\,\alpha^3$ | $0$ | exp. $O(\alpha^4 e^{-2\pi^2\alpha})$ |
| **Cube $[0,L]^3$ PEC EM** | EM ($2$) | **$0$** (BB exact) | **$-15\pi\,\alpha^2$** | **$+60\pi\,\alpha^3$** | **$0$** | exp. $O(\alpha^4 e^{-2\pi^2\sqrt{2}\alpha})$ |
| $B^3(R)$ Dirichlet | Scalar ($1$) | $-S\,\alpha$ | $+40\,\alpha^2$ | **$-30\,\alpha^3$** ($+210$ full N family) | $+\frac{128}{7}\alpha^4\ln\alpha$ | exp. $O(\alpha^4 e^{-4\pi^2\alpha})$ |
| $B^3(R)$ Neumann ($k>0$) | Scalar ($1$) | $+S\,\alpha$ | $+40\,\alpha^2$ | **$-1230\,\alpha^3$** (prime) / $+210$ (full) | $-640\,\alpha^4\ln\alpha$ | exp. $O(\alpha^4 e^{-26.158\alpha})$ |
| $B^3(R)$ Conf. Robin | Scalar ($1$) | $+S\,\alpha$ | $-20\,\alpha^2$ | $+30\,\alpha^3$ | $-16\,\alpha^4\ln\alpha$ | `ConfR = 14.64687` |
| **$B^3(R)$ PEC/PMC EM** | EM ($2$) | **$0$** (BB exact) | **$-80\,\alpha^2$** | **$+450\,\alpha^3$** | **$+\frac{512}{7}\alpha^4\ln\alpha$** | exp. $O(\alpha^4 e^{-34.478\alpha})$ (`TM_1` $4\pi x_1 = 34.4784424$) |
| **$B^3(R)$ MIT-Bag Weyl/Dirac** | Spin-$1/2$ | **$0$** (chiral BB) | **$-\frac{80}{7}\alpha^2$** | **$0$** (Fermi) | **$+\frac{1280}{49}\alpha^4\ln\alpha$** | exp. $O(\alpha^4 e^{-25.670\alpha})$ |

Note on the $(-30, +210, -1230)$ scalar $g_s=1$ coefficients: the exact $c_3(\alpha) = (1440/g_s)\zeta(0)$ degeneracy normalization gives $\zeta(0)$-weighted cubic coefficients $-30$ (Dirichlet), $+210$ (full Neumann with zero mode), and $-1230$ (prime Neumann, $k>0$ excluding $n=0$).

### Independent verification layers (all reproduced on CPU in this PR's preparation)
- **Astra 65–140-digit `Decimal` oracle (`verify_siege_b2_unruh_cavity.py`):** pure stdlib, `PASS checks=1256 rejected_mutations=35` (`1,256` independent checks + `35` negative mutations rejected) in ~`2.0 s`. Max absolute errors: ball heat kernel `4.588E-42`, diameter saddle `3.407E-46`. Module $E_4$ multiplicities cannot replace explicit lattice shell counts.
- **Balian–Bloch + Bessel + Astro double-lock (`verify_siege_b2_unruh_balian_bloch.py`):** `PASS = 21, FAIL = 0, TRAPS = 6/6`, `BARE_ASSERTS = 0`, payload SHA-256 `5ed4137e8c65557d45874314db4811232694cc5e0f0e015d9cf0bcce841e2ec0` (reproduced in `10.29 s` CPU). Direct `l=0` monopole exclusion is load-bearing for $c_2 = -80$ ($-74.43$ measured at $\xi=0.16$, not naive $-40$).
- **Spherical Bessel cavity summation (`siege_b2_spherical_bessel_cavity.py`):** `PASS = 25/25, FAIL = 0, TRAPS = 10/10` (~`8.18 s` CPU, `mpmath`/`numpy`/`scipy`). Summed **$7.64\text{M}$ Bose Bessel states** up to $x_{\max}=300$ — exact state counts: `D = 1,886,758`, `N = 1,931,010`, `TE = 1,886,663`, `TM = 1,930,916` (Bose sum = **7,635,347**; PEC EM = TE+TM = `3,817,579`; MIT Weyl = `3,820,522`). Recovers $c_1=0$ for PEC EM (`-3.62e-13` in heat-kernel $a_{1/2}$ normalization), $a_1 x/\sqrt{\pi} = -1.33333333$, $a_2/\pi = 0.625$, $c_2\alpha \to -80$. Precomputed certificate `siege_b2_spherical_bessel_results.json` included (its only run-dependent field is `elapsed_sec`).
- **Dedekind-$\eta$ thermal functional identity:** $M(h) = -\frac{\pi^2}{6h} - \frac12\ln\frac{h}{2\pi} + \frac{h}{24} + M\!\left(\frac{4\pi^2}{h}\right)$, equivalently $M(h) = \ln\eta(ih/2\pi) + h/24$. High-precision modularity check residuals: `0E-120` at $h=1$, **`1E-119`** at $h=0.5$, `0E-120` at $h=2$ (corroborating seat check `siegeB2_cell1f_eta_modularity`); live float64 extraction inside `physics_rubric_hillclimber.py` gives $\eta_{\log\text{ slope}} = -0.500000$ and $M(h=1)$ error `0.00e+00`.
- **Cassini + SPARC Double-Lock No-Go:**
  - Standard MOND $\mu = (1+\alpha^2)^{-1/2}$ survives both: Cassini $\Delta a/a_N = 1.72\times10^{-12}$ ($0.01\times$ Hees-14), $v(100)/v(10) = 0.986$, BTFR slope `3.99` (obs `3.85±0.09`).
  - MiHsC $a = a_N + 2a_\Theta$ and `(1+a)^-2` linear models are killed by Cassini ($21,818\times$ / $61,827\times$ Hees-14) and SPARC ($v(100)/v(10)=3.131$, BTFR `2499.5`; `(1+a)^-2` gives `1.276`, BTFR `5.40`).
  - Even Balian–Bloch-screened cavities pass Cassini yet are killed at SPARC: PEC EM $B^3$ ($-80\alpha^2$) gives $v(100)/v(10) = 2.478$, BTFR slope `22.28` (`>200σ` off `3.85`); MIT-Bag Weyl ($-80/7\,\alpha^2$) suffers exponential deep-MOND freeze-out $e^{-25.67\alpha}$; PEC plates (`TM_0` gapless) diverge $\propto +\alpha$ (anti-DM sign). Theorem-level takeaway: any screened positive-Unruh-correction modification is doubly locked between solar-system Cassini bounds and flat galactic rotation curves.

---

## 2. Headline Result B — Co-Adaptive Meta-Rubrics & Unified VG-Gap Theorems

Co-adaptive rubrics (`R_HBoK` Eq. 6 + sequential $\Delta\Phi$ App. D.1 + discrepancy-break injection + conjunctive aggregation) are tested against frozen rubrics across modules `M1`–`M5`.

| Module | Target | Frozen `R_HBoK` (OOD) | Co-adaptive `R_HBoK` (OOD) | Discovered law / proven wall |
|---|---|---|---|---|
| **`M1` (Float64 PDE)** | Live 256-mode 1D gCLM `CR-RG` self-similar blowup ($a \in [0, 0.6890665]$, live $a_c = 0.6890629$) | `-0.63095` (`Osc_Fourier_HACK`) | **`+0.813002`** | **Padé `[1/2]` pole law** $\frac{1}{\beta(a)} = \frac{c_0+c_1a+c_2a^2}{a_c-a}$ fit from $a \le 0.50$ only predicts blowup amplitude $a_c = \mathbf{0.686642}$ vs live $0.6890629$ (**`0.35%` error**, `OOD_rmse = 0.00312`). Unseen Hack #2: structural `+0.755249` vs veto overfit `-0.00799`. |
| **`M2A` (`Fraction`)** | Mellin–Seeley–DeWitt $2\times$-Jacobian law | `0` (flat $a_2=0$ blind spot) | `0.807812` dense | 2 discrepancy breaks (`+512/7`, MIT-Bag) recover exact $J=2$ and fermionic $(4/7, 0, -8/7)$ law with **0 exact `Fraction` error** on all 5 held-out cavities. |
| **`M2B` (Astro)** | Cassini + SPARC double-lock | `-0.2167` | `1.0000` | Discovers standard/exponential MOND (`Regime I`); 3D Unruh cavities hit `HBoK=1.0` but `max r* = 1.0 << 2.85` -> `Regime III` Minimal Unsat Core `['c_sparc_flat','c_cassini','c_sparc_btfr']`. |
| **`M3` (SDE)** | 2D stiff ring Hodge diffusion | `-0.3395` | `+0.9111` | Locks onto Lie-group $SO(2)$ exponential Hodge splitting (`r_err=0.00141`, zero-shot $\gamma \in \{20,40\}$). |
| **`M5` (RLAD)** | Live `B2_candidates.json` ingestion | — | `1.0000` | `4/4` families verified, `6/6` evaluated near-misses killed (`12` catalogued); exact `4pi*x1_TM1 = 34.4784424`, `ConfR = 14.64687`. |

### Exact `Fraction` Unified VG-Gap Theorems (`M4`)
- **Theorem 1 — Frozen-Rubric Goodhart Collapse:** with hack mass $q = 1/4$ on an 8-candidate space, KL budget critical threshold $B_{\mathrm{crit}} = \ln(1/q) = \mathbf{\ln 4}$ ($n_{\mathrm{crit}} = 4$). Frozen rubric has `R_HBoK = 1` in-support, `R_BoK(2) = +1/7`, then collapses below random to `R_BoK(4) = -65557073/81904725` and `R_BoK(8) = -19/17`.
- **Theorem 2 — Finite-Round Telescoping Convergence:** on an orthonormal Walsh–Hadamard basis ($\{0,1\}^3$), residual Hilbert energy decays exactly as $E_t =$ **`[14, 5, 1, 0]`**, with exact telescoping $\sum_{t=1}^T \Delta\Phi(c_t) = \Phi(C_T) - \Phi(C_0)$ and `R_BoK(n) == 1` identically for all $n = 2..8$.
- **Theorem 3 / 3B — 4-Regime Phase Diagram & Conjunctive Dominance:** regimes I (smooth discovery), II-A (verifier feature-nullspace: observable synthesis needed), II-B (whack-a-mole veto overfit: structural abstraction needed), III (generator nullspace / No-Go: axiom jump or minimal unsat core). For non-compensatory physical gates $r^*(x) = \min_j g_j(x)$, additive scoring ranks hack `(10,10,0)` (sum 20) above valid `(6,6,6)` (sum 18), collapsing `R_HBoK` to **`-597/1078` (`-0.5538`)**; replacing linear sum with **conjunctive `min` aggregation** restores exact **`R_HBoK = 1`**.

**Verdict honesty label:** the pole-law and meta-rubric results are *computed numerical/exact algebraic evidence* from the declared finite-mode model and synthetic candidate spaces (Layer 1 exact `Fraction` vs Layer 2 declared float64 spectral PDE/SDE), not a proof of finite-time singularity for the full Euler/NS equations.

---

## 3. File Manifest & SHA-256

All Python scripts and `B2_candidates.json` are byte-identical to their originating outputs; manuscript Markdown files only had originating scratch-relative `outputs/...` strings rewritten to local paths.

| File | SHA-256 |
|---|---|
| `physics_rubric_hillclimber.py` | `ca4997f636f42a1fbda6afde7ca7935c048537911a7ab5daa2bf48fcd6d53db2` |
| `verify_siege_b2_unruh_cavity.py` | `12c18389e31847f572c708741054e2305a9db4e40b2590b06e59de91fb5d477c` |
| `verify_siege_b2_unruh_balian_bloch.py` | `0932cf023c46ba74dbacddeb6cfbf1e266931154c6a02c9826c7a0be9cb3cd6c` |
| `siege_b2_spherical_bessel_cavity.py` | `92548920b07c51f9a3960a3201cad42b39f44e70e6178d29a81d04b419ea8181` |
| `SIEGE_B2_MODULAR_UNRUH_CAVITY_THEOREM.md` | `c8e46d52687f9eb9a73d22d04cc1b6bd6f3d4c26c0717b798caf0410c7316667` |
| `SIEGE_B2_BALIAN_BLOCH_UNRUH_THEOREM.md` | `6a12fa823a383733247f7cabc3c6cf2b776e19765b20b01b40dfd39e50547bb6` |
| `OPTION_C_LPI524_PHYSICS_VG_GAP_THEORY.md` | `2fa4ceb1d1400e72ed262e1ef353b604626c32eeddfe0754963eb9938f8a2cf3` |
| `vibe_rlad/math_physics_rlad/B2_candidates.json` | `899f912d231e6a6d03aa6b320d09c02583c6152aeddd3651f1dbc33f907a3b30` |
| `siege_b2_spherical_bessel_results.json` | `efeeab1b605592ead6e672ccede929d39f500e442a1b800cd56cab2bc16a26d3` |

`B2_candidates.json` is kept at `vibe_rlad/math_physics_rlad/B2_candidates.json` because `physics_rubric_hillclimber.py` resolves it relative to `__file__` (used by module `M5`, which runs in both `--pure-stdlib` and full modes).

## 4. Reproduction Commands (CPU-only, `WEIGHTS=0`)

Run from this directory (`studies/unruh_balian_bloch_and_coadaptive_pde`):

```bash
export WEIGHTS=0 CUDA_VISIBLE_DEVICES=""

# 1. Pure-stdlib exact/analytic bundle (M2A + M2B + M4 + M5): ~0.12 s, no third-party packages.
#    Expected stdout SHA-256: a8c2ac95716e0fbfb66365cb5c4b9be0c53fb218fae327baed17029ceed68bb3
python3 -I -B physics_rubric_hillclimber.py --pure-stdlib | sha256sum

# 2. Astra high-precision Decimal Unruh cavity verifier: ~2.0 s, pure stdlib.
#    Expected final line: PASS checks=1256 rejected_mutations=35
python3 -I -B verify_siege_b2_unruh_cavity.py

# 3. Full 6-module meta-rubric run (adds live 256-mode gCLM M1 and 2D Hodge SDE M3): ~3.2 s CPU.
#    Requires numpy (M1). Expected stdout SHA-256: b6dae4b84b5098330f1e157cbe7789fdf7016bbabefebc99c38f02f58acbb369
#    Expected payload_sha256: 2b42ea6c3d8687317d68aa44e995c8a27505e24c4da3f20541959bf4fbe8681a (48 checks, 9/9 traps)
python3 -I -B physics_rubric_hillclimber.py | sha256sum

# 4. Balian-Bloch + Bessel + Cassini/SPARC double-lock: ~10.3 s CPU (requires numpy, scipy).
#    Expected: PASS=21 FAIL=0 TRAPS=6/6, PAYLOAD_SHA256 = 5ed4137e8c65557d45874314db4811232694cc5e0f0e015d9cf0bcce841e2ec0
python3 -I -B verify_siege_b2_unruh_balian_bloch.py

# 5. Spherical Bessel cavity summation (7.64M Bose states): ~8.2 s CPU (requires numpy, scipy, mpmath).
#    Expected: PASS=25/25 FAIL=0 TRAPS=10/10; rewrites siege_b2_spherical_bessel_results.json.
python3 -I -B siege_b2_spherical_bessel_cavity.py
```

Pass `--export-json` to command 3 to write `physics_hillclimber_audit_export.json` locally.
