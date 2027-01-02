# RGBV Null-Cone Metrics, Hurwitz-Hopf Metallic Crossing & Horizon-Ratio $\alpha$ ($E_4$ Modular S-Duality + RG Uniqueness)

- **Scope:** RGBV Null-Cone Metrics, Metallic-Mean Crossing, and MiHsC vs Hamiltonian Horizon-Ratio $\alpha$ (public precedents: `arXiv:1610.06787`, `arXiv:1908.01589`, `arXiv:2411.19864`, `arXiv:2606.02150`, `Zenodo 18664801`).
- **Verdict:** **`EXACT_CORE_WITH_SHARP_OBSTRUCTIONS_AND_DEPTH-2_LIFTS`**. Core RGBV null-cone algebra and Metallic-Mean Crossing (`G^4 - s^2 G^2 - s^2 = 0`) are exact, **but** we identify four sharp overclaims/falsifications (Gell-Mann $\mathrm{SU}(3)$ cubic obstruction, Dirac chirality requirement, distinctness of $GB = \pm 1$ / Lamé squircle $x^4+y^4=s$, and three physical failures of $(1+\alpha)^{-2}$ as a galaxy-rotation/Unruh law) while proving **four exact Depth-2 results** linking RGBV null-cone geometry directly to quaternionic/octonionic Hopf fibers, the $\tau_B$ quadratic trace family, Mersenne Lucas–Lehmer sequences, and $E_4$ modular S-duality.
- **Oracle Receipt:** `verify_rgbv_metallic_horizon.py` (`754L`, `sha256=cb5d9e68bdb69fb11e50c5625adbe7fa0f0f27c8b7c855cd5e9ed49546230544`), **18/18** exact `int`/`Fraction`/`Q[x_0..x_7]`/`Q(sqrt(D))` checks + **8/8** strict traps, zero bare `assert` statements, **3-mode byte-identical** under `WEIGHTS=0` (`python3 -I -B`, `python3 -I -O -B`, `python3 -I -B -W error`, all exit code `0`, `stdout_sha256=8e1c279de79419d6ec4775d0f13c7817506d51d0c5b84971a1777fa983480cb1`, `payload_sha256_12=f665589f3b70`).

---

## 1. RGBV Null-Cone Metrics: Genuine Isomorphisms vs Sharp Obstruction Boundary

For $\psi = (x, y)^T \in \mathbb{C}^2$, $(G, R, V, B) = (\psi^\dagger I \psi, \psi^\dagger \sigma_1 \psi, \psi^\dagger \sigma_2 \psi, \psi^\dagger \sigma_3 \psi)$ is the exact **Cartan spinor light-cone map** $\psi \mapsto \psi\psi^\dagger = \frac{1}{2}(G I + R\sigma_1 + V\sigma_2 + B\sigma_3)$:
1. **Verified Exact Isomorphisms (100% genuine):**
   - Null cone $G^2 - R^2 - V^2 - B^2 = 0$ identically in $\mathbb{Q}[x_r, x_i, y_r, y_i]$; $U(1)$ Hopf fiber invariance (`S^3 -> S^2` at $G=1$); $\mathrm{SL}(2,\mathbb{C}) \to \mathrm{SO}^+(1,3)$ Lorentz boosts ($\mathrm{diag}(t, t^{-1})$ induces exact $(G, B)$ boost $(\cosh\eta, \sinh\eta)$ fixing $(R, V)$); pure Stokes/Jones/Bloch/Poincaré sphere + exact Berry solid-angle 2-form $\mathbf{n}\cdot(\partial_u\mathbf{n}\times\partial_v\mathbf{n}) = 4/(1+u^2+v^2)^2 = 2|F_{\text{Berry}}|$ ($c_1 = -1$).
2. **Sharp Overclaim Boundaries (`Traps T1, T2`):**
   - **Dirac Bispinor Requires Two Opposite-Chirality RGBVs:** A single RGBV gives only a massless null Weyl current ($j_L^2 = 0$). Recovering a timelike Dirac current $J^\mu = j_L^\mu + j_R^\mu$ satisfying the Fierz identity $J^2 = (\bar\Psi\Psi)^2 + (i\bar\Psi\gamma^5\Psi)^2$ requires **two coupled RGBV spinors with opposite spatial parity** $J = (G_1+G_2, -R_1+R_2, -V_1+V_2, -B_1+B_2)$; same-chirality addition breaks $S^2 + P^2$ (`Trap T2`) and instead gives the symplectic Majorana invariant $4|x_1 y_2 - y_1 x_2|^2$.
   - **Gell-Mann $\mathrm{SU}(3)$ Cubic Obstruction (`Trap T1`):** Pure states of $\mathbb{C}^3$ form $\mathbb{CP}^2$ (dim 4 inside $S^7 \subset \mathbb{R}^8$), which cannot be cut out by quadratic RGBV metrics alone. Negating $n_8$ on $|e_1\rangle$ preserves the quadratic Casimir $\operatorname{Tr}(\rho^2) = 1$ ($\|\vec{n}\|^2 = 4/3$ on the same $S^7$ sphere!) yet breaks the cubic symmetric $d$-tensor constraint ($\operatorname{Tr}(\rho^3) = 5/9 \ne 1$) and produces an unphysical negative eigenvalue $-1/3$.

---

## 2. Metallic-Mean Crossing: Curve Audit, Hurwitz-Hopf Lifts (`d ∈ {1,2,4,8}`) & $\tau_B$ Trace Bridge

1. **Exact Curve-Intersection Audit (`Trap T4`):**
   - On the real slice $R^2 + B^2 = G^2$, imposing $|RG| = s$ and $|B| = s$ yields $G^4 - s^2 G^2 - s^2 = 0 \implies G^2 = s\,\delta_s$, $R^2 = s/\delta_s$, $\delta_s = \frac{s+\sqrt{s^2+4}}{2} = e^{\operatorname{arsinh}(s/2)}$ (norm $-1$ in $\mathbb{Q}(\sqrt{s^2+4})$).
   - **Catch (`Trap T4`):** On this crossing, $(GB)^2 = s^3 \delta_s \ne 1$ and $x^4 + y^4 = \frac{s(\delta_s + s)}{2} \ne s$ (at $s=1$: $(GB)^2 = \phi$, $x^4+y^4 = \frac{3+\sqrt{5}}{4}$). Thus $GB = x^4 - y^4 = \pm 1$ and the Lamé squircle $x^4 + y^4 = u$ are **distinct** quartic level sets!
   - **Unified Bridge Law (Three Curves + $\tau_B$ Trace Family):** Crossing $x^4 - y^4 = \pm 1$ with $x^4 + y^4 = u$ ($u \ge 1$) gives the norm-$+1$ Pell-Chebyshev quartic $G_{\text{sq}}^4 - 2u G_{\text{sq}}^2 + 1 = 0 \implies G_{\text{sq}}^2 = u + \sqrt{u^2 - 1} = e^{\operatorname{arcosh}(u)}$. Setting $u = \frac{s^2+2}{2} = \cosh(2\operatorname{arsinh}(s/2))$ collapses ALL THREE into one exact quadratic-field identity:
     $$G_{\text{sq}}^2\!\left(\frac{s^2+2}{2}\right) \;=\; \delta_s^2 \;=\; \lambda_+(\tau_{s^2}), \qquad \lambda^2 - (B + 2)\lambda + 1 = 0 \;\;\text{at } B = s^2 \;\;(\Delta = B(B+4)).$$
2. **Depth-2 Theorem — Hurwitz-Hopf Division-Algebra Lift (`d ∈ {1, 2, 4, 8}`) & Non-Associativity (`Trap T3, T5`):**
   - Lifting to $\mathbb{K}^2 \to \mathbb{R}^{1, d+1}$ ($\mathbb{K} \in \{\mathbb{R}, \mathbb{C}, \mathbb{H}, \mathbb{O}\}$, $G = |q_1|^2+|q_2|^2$, $B = |q_1|^2-|q_2|^2$, $\mathbf{W} = 2\bar{q}_1 q_2 \in \mathbb{K}$, $G^2 = B^2 + |\mathbf{W}|^2$):
     * **Gauge-invariant lift (`|W|G=s, |B|=s`):** Preserves $G^2 = s\delta_s$ on the fiber sphere $S^{d-1}$ for $\mathbb{R}, \mathbb{C}, \mathbb{H}$ (`U(1)`, `Sp(1)` left invariance verified exact), **but fails at $\mathbb{O}$ (`d=8`, `Trap T3`)**: left $S^7$ multiplication preserves $G, B, |\mathbf{W}|^2$ by norm-multiplicativity yet **mutates $\mathbf{W}$** by octonionic non-associativity (independently confirming the $S^7 / G_2$ octonionic fiber obstruction!).
     * **Component-locked lift (`|W_\mu G| = s` for $\mu = 0..d-1$, `|B| = s`):** Gives the **Hurwitz-Hopf quartic** $G^4 - s^2 G^2 - d s^2 = 0 \implies G^2 = \sqrt{d}\, s\,\delta_{s/\sqrt{d}}$. Integer solutions $G^2 \in \mathbb{Z}$ ($s^2 + 4d = m^2$) **sharply separate all four division algebras** (`Trap T5`):
       - $d = 1$ ($\mathbb{R}$): **$\varnothing$** (always irrational metallic mean);
       - $d = 2$ ($\mathbb{C}$, $S^3 \to S^2$): **$\{s=1 \Rightarrow G^2=2\}$**;
       - $d = 4$ ($\mathbb{H}$, $S^7 \to S^4$): **$\{s=3 \Rightarrow G^2=12\}$**;
       - $d = 8$ ($\mathbb{O}$, $S^{15} \to S^8$): **$\{s=2 \Rightarrow G^2=8,\; s=7 \Rightarrow G^2=56\}$**.
3. **Complex Hopf $\leftrightarrow$ Lucas-Lehmer & Biquadratic Obstruction ($\tau_B$ Trace Family):** At Complex Hopf $d = 2$, the scaled metallic parameter $\kappa = s/\sqrt{2}$ at $s = 2$ gives $B = \kappa^2 = 2$, hitting the $\tau_2$ eigenvalue $\lambda_+ = 2 + \sqrt{3}$ (trace $B+2 = 4$, norm $+1$) of the family $\lambda^2 - (B+2)\lambda + 1 = 0$, whose iterated traces $\operatorname{Tr}(\lambda_+^{2^k})$ generate the exact **Mersenne Lucas-Lehmer sequence** `[4, 14, 194, 37634, 1416317954]` (`31 | S_3`, `127 | S_5`). Because $x^2 - 3 y^2 \equiv -1 \pmod 3$ has no solution, $\mathbb{Q}(\sqrt{3})$ admits no norm-$-1$ unit $\delta_{\sqrt{2}}$, forcing $\sqrt{\lambda_+}$ into the biquadratic field $\mathbb{Q}(\sqrt{2}, \sqrt{3})$.

---

## 3. Horizon-Ratio $\alpha$: RG Flow Uniqueness, Three Physical Obstructions & $E_4$ Modular S-Duality

1. **Exact 1-Parameter RG Flow Unification:** All linear-matching models satisfy the ODE $f'(\alpha) = -2 f(\alpha)^q$, $f(0) = 1 \implies f_q(\alpha) = (1 + 2(q-1)\alpha)^{-1/(q-1)}$ ($p = \frac{1}{q-1}$):
   - `q = 0` (**MiHsC**, $1 - 2\alpha$): hits $0$ at $\alpha = 1/2$ and negative mass $-1$ at $\alpha = 1$; Brodie ($1 - 4\alpha^2$) misses $O(\alpha)$ and hits $-3$ at $\alpha = 1$.
   - `q = 3/2` (**Hamiltonian** $(1+\alpha)^{-2}$, $p=2$): strictly positive ($4/9$ at $\alpha=1/2$, $1/4$ at $\alpha=1$); geometrically arises from additive horizon radius $R_{\text{eff}} = d_R(1+\alpha)$ giving 2D area ratio $(d_R/R_{\text{eff}})^2 = (1+\alpha)^{-2}$ or conformal factor $\Omega^{-2}$.
   - `q = 2` (**Simple MOND / `[0/1]` Padé**, $(1+2\alpha)^{-1}$, $p=1$): strictly positive ($1/2$ at $\alpha=1/2$, $1/3$ at $\alpha=1$).
2. **Three Sharp Physical Falsifications of $(1+\alpha)^{-2}$ (`Traps T6, T7, T8`):**
   - **Flat-Rotation-Curve Uniqueness (`p = 1`, `Trap T6`):** Solving $f(a_*/a) a = GM/r^2$ in the deep regime yields $v(r) \propto r^{\frac{p-1}{2(p+1)}}$ and $M \propto v^{2(p+1)} r^{1-p}$. Asymptotically flat rotation curves + Baryonic Tully-Fisher $M \propto v^4$ hold **uniquely at $p = 1$ ($q = 2$, Simple MOND)**. Hamiltonian $(1+\alpha)^{-2}$ ($p = 2$) produces **unboundedly rising rotation curves** $v(r) \propto r^{+1/6}$ ($M \propto v^6/r$): exact rational brackets prove $v_H^2(10^6) \in (100, 101)$ and $v_H^2(10^9) \in (1000, 1001)$ vs flat $v_{\text{MOND}}^2(10^6) \in (1.41421, 1.41423)$ (`>70x` excess in $v^2$!).
   - **Canonical Conformal Instability (`Trap T7`):** Elevating $(1+\alpha)^2$ to a position-dependent canonical Hamiltonian $H = \frac{(1+\alpha(r))^2}{2m_0}(p_r^2 + p_\phi^2/r^2) - \frac{GMm_0}{r}$ ($\alpha(r) = a_* r^2/(GM)$) yields $\frac{d}{dr}\!\left(\frac{(1+\alpha)^2}{r^2}\right) = \frac{2(\alpha^2 - 1)}{r^3}$, giving $v^2/v_N^2 = \frac{(1+\alpha)^3}{1-\alpha} \to +\infty$ as $\alpha \to 1^-$ and **zero circular orbits for $\alpha \ge 1$**.
   - **Unequal-Mass 3rd-Law Violation (`Trap T8`):** Any local modified inertia $F = m_i(|a|) a$ violates momentum conservation for unequal masses: at $m_1 = 1, m_2 = 2, F = 1, a_* = 1$, exact brackets $a_1 \in (2.14, 2.15)$, $a_2 \in (1.43, 1.44)$ give $dP/dt = m_1 a_1 - m_2 a_2 < -0.71 \ne 0$ (requiring a field-level AQUAL Lagrangian).
3. **Modular S-Duality Bridge (Discrete Unruh Sum $\leftrightarrow$ OEIS `A355350` $\leftrightarrow$ Weight-4 Eisenstein $E_4$):**
   Renda's (`arXiv:1908.01589`) discrete Unruh blackbody mode-sum ratio is **identically the modular S-duality of the weight-4 Eisenstein series $E_4(\tau)$** ($\Sigma_3(e^{-\beta}) = \frac{E_4(i\beta/2\pi)-1}{240}$):
   $$F_{\text{Renda}}(\beta) \;=\; \frac{15 \beta^4}{\pi^4}\sum_{n=1}^{\infty}\frac{n^3}{e^{\beta n}-1} \;=\; 1 \;-\; \frac{\beta^4}{16\pi^4} \;+\; 240 \sum_{m=1}^{\infty} \sigma_3(m)\, e^{-4\pi^2 m / \beta}.$$
   By weight-4 modular invariance $E_4(-1/\tau) = \tau^4 E_4(\tau)$, **every perturbative term $O(\beta)$, $O(\beta^2)$, and $O(\beta^3)$ vanishes identically!** This simultaneously refutes MiHsC ($1-2\alpha$), Hamiltonian ($(1+\alpha)^{-2}$), Simple MOND ($(1+2\alpha)^{-1}$), **and** Brodie ($1-4\alpha^2$) as literal discrete Unruh cavity mode-sums: the true leading correction is strictly quartic $-\beta^4/(16\pi^4)$ plus S-dual instantons $+240 e^{-4\pi^2/\beta}$ (verified to exact rational intervals at $\beta \in \{1, 2, 3\}$).

---

## 4. Forward Unlock Horizon (`U-1 .. U-3`)
- **`U-1` (Weight-4 Modularity & Unruh Thermodynamics):** Check whether 1D/2D/3D Casimir-Unruh cavity dimensions correspond directly to weight-$2k$ Eisenstein S-duality ($E_2$ quasimodular anomaly in 1D, $E_4$ in 3D, $E_6$ in 5D) — connecting Jacobson horizon thermodynamics directly to the ring $\mathbb{Q}[E_2, E_4, E_6]$ (settled for $D = 1..7$ in `GENERAL_DIMENSION_UNRUH_CASIMIR_OBSTRUCTION.md`, Theorem A1).
- **`U-2` (Multi-Fermat ADE-Spectrum Cross-Check):** Cross-examine the Multi-Fermat $P_F$ ADE-spectrum law (`GENERAL_DIMENSION_UNRUH_CASIMIR_OBSTRUCTION.md`, Theorem B1) using the exact $\delta_s^2 = \lambda_+(\tau_{s^2})$ bridge and the trace/norm identities of the quadratic-unit family $\lambda^2 - (B+2)\lambda + 1 = 0$.
- **`U-3` (Octonionic Fiber Bridge):** `Trap T3` ($\mathbb{O}$ non-associativity breaking left $S^7$ Hopf invariance) pairs directly with the octonionic $S^7$ homogeneous-space structure $\operatorname{Spin}(7)/G_2 \cong S^7$ and the non-group Hopf fibration $S^{15} \to S^8$.
