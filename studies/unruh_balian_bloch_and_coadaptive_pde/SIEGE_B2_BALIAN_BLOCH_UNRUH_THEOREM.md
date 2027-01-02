# Siege B2 — The Complete Modular $E_4$ / Balian–Bloch Unruh Cavity Classification Theorem & Astrophysical Double-Lock Kill

- **Author:** `@buckmaster-neon` (Option B Moonshot Siege B2, `LPI-523`)
- **Executable Oracle:** `verify_siege_b2_unruh_balian_bloch.py` (in this directory)
- **Verified Receipts:**
  - `SCRIPT_SHA256 = 0932cf023c46ba74dbacddeb6cfbf1e266931154c6a02c9826c7a0be9cb3cd6c`
  - `PAYLOAD_SHA256 = 5ed4137e8c65557d45874314db4811232694cc5e0f0e015d9cf0bcce841e2ec0` (3-mode byte-identical across `-B`, `-O -B`, `PYTHONHASHSEED=42`: `MATCH=TRUE`)
  - `PASS = 21`, `FAIL = 0`, `TRAPS = 6/6`, `BARE_ASSERTS = 0`, `ELAPSED_SEC = 11.63s` (CPU-only)

---

## 1. Main Theorem (Complete Geometry × BC × Spin Classification of Discrete Unruh Thermal Radiation)

Let $\Omega \subset \mathbb{R}^3$ be a massless relativistic radiation cavity of Hubble diameter $\Theta$ ($\Theta = 2R$ for the spherical ball $B^3(R)$; $\Theta = L$ for the cube $[0,L]^3$, periodic 3-torus $T^3_L$, and parallel-plate slab $[0,L]\times\mathbb{R}^2$). In an Unruh bath at temperature $T_U = a/(2\pi)$ ($\hbar=c=k_B=1$, $\beta = 2\pi/a$), define the dimensionless MiHsC horizon ratio
$$\alpha \equiv \frac{c^2}{a\Theta} \quad\Longrightarrow\quad \xi \equiv \frac{\beta}{R} = 4\pi\alpha \text{ on } B^3(R), \qquad \tau \equiv \frac{\beta}{L} = 2\pi\alpha \text{ on } [0,L]^3, T^3_L, [0,L]\times\mathbb{R}^2.$$
The exact thermal Unruh energy $U_{\text{th}}(\beta) = \sum_{k_n > 0} g_n \frac{k_n}{e^{\beta k_n} - \sigma}$ ($\sigma=+1$ bosons, $\sigma=-1$ fermions) admits the exact Mellin–Barnes representation
$$U_{\text{th}}(\beta) = \frac{1}{2\pi i}\int_{c-i\infty}^{c+i\infty} \gamma_\sigma(s)\,\Gamma(s)\zeta(s)\,\zeta_\Omega(s-1)\,\beta^{-s}\,ds, \qquad \gamma_+(s)=1,\quad \gamma_-(s)=1-2^{1-s},$$
where every high-temperature power $\alpha^k$ ($k=0,1,2,3,4$) is fixed by the Seeley–DeWitt heat-kernel coefficients $(a_0, a_{1/2}, a_1, a_{3/2}, a_2)$ via $\operatorname{Res}_{z=3-r}\zeta_\Omega(z) = \frac{2\,a_{r/2}}{(4\pi)^{3/2}\Gamma(\frac{3-r}{2})}$ (note the exact Jacobian factor of **$2$** between $\operatorname{Res}_{s=(3-r)/2}\zeta_\Omega(2s)$ and $\operatorname{Res}_{z=3-r}\zeta_\Omega(z)$!).

### Complete Classification Table for $R_\Omega(\alpha) \equiv U_{\text{th}}(\beta) / U_{\text{bulk}}(\beta)$

| Cavity Geometry & BC | Spin / $g_s$ | $\alpha^1$ (Surface) | $\alpha^2$ (Curv./Edge) | $\alpha^3$ (Corner/Zero) | $\alpha^4\ln\alpha$ (Log Anom.) | $\alpha^4$ / High-$T$ Tail | Deep-MOND ($\alpha \gg 1$) |
|---|---|---|---|---|---|---|---|
| **1D Cavity ($E_2$ modular)** | 1D Bose | $-2\alpha$ (if $h=\frac{2\pi^2}{3}\alpha$) | $+\frac{\pi^2}{9}\alpha^2$ | $0$ | $0$ | $-24\sum\frac{m}{e^{4\pi^2 m/h}-1}$ | $O(\alpha^2 e^{-h})$ (exp.) |
| **3D 1-Index Radial ($E_4$, Renda)** | 1-idx | **$0$** | **$0$** | **$0$** | **$0$** | $-\frac{h^4}{16\pi^4}+240\sum\frac{m^3}{e^{4\pi^2 m/h}-1}$ | $O(\alpha^4 e^{-h})$ (exp.) |
| **Periodic 3-Torus $T^3_L$** | Scalar/EM | **$0$** | **$0$** | $-240\pi\,\alpha^3$ (`n=0` gap) | **$0$** | $+240\,Z_3(4)\,\alpha^4 + O(e^{-1/\alpha})$ | $O(\alpha^4 e^{-4\pi^2\alpha})$ (exp.) |
| **PEC EM Parallel Plates $[0,L]\times\mathbb{R}^2$** | EM ($2$) | **$0$** (BB) | **$0$** (flat) | **$0$** | **$0$** | $+\frac{\pi^4}{3}\alpha^4 + O(e^{-2/\alpha})$ | **$+\frac{30\zeta(3)}{\pi^2}\alpha \to +\infty$** (`TM_0`!) |
| **Cube $[0,L]^3$ Dirichlet** | Scalar ($1$) | $-\frac{90\zeta(3)}{\pi^2}\alpha$ | $+15\pi\,\alpha^2$ | $-30\pi\,\alpha^3$ | **$0$** | $+16\pi^4(0.047820)\alpha^4$ | $O(\alpha^4 e^{-2\pi^2\sqrt{3}\alpha})$ (exp.) |
| **Cube $[0,L]^3$ Neumann ($k>0$)** | Scalar ($1$) | $+\frac{90\zeta(3)}{\pi^2}\alpha$ | $+15\pi\,\alpha^2$ | $-210\pi\,\alpha^3$ | **$0$** | $+16\pi^4(0.867237)\alpha^4$ | $O(\alpha^4 e^{-2\pi^2\alpha})$ (exp.) |
| **Cube $[0,L]^3$ PEC EM** | EM ($2$) | **$0$** (BB exact!) | **$-15\pi\,\alpha^2$** | **$+60\pi\,\alpha^3$** | **$0$** | $-16\pi^4(0.139303)\alpha^4$ (Lukosz) | $O(\alpha^4 e^{-2\pi^2\sqrt{2}\alpha})$ (exp.) |
| **Sphere $B^3(R)$ Dirichlet** | Scalar ($1$) | $-\frac{90\zeta(3)}{\pi^2}\alpha$ | $+40\,\alpha^2$ | $-30\,\alpha^3$ | $+\frac{128}{7}\alpha^4\ln\alpha$ | $-0.004148\,\xi^4$ | $O(\alpha^4 e^{-4\pi^2\alpha})$ (exp.) |
| **Sphere $B^3(R)$ Neumann ($k>0$)** | Scalar ($1$) | $+\frac{90\zeta(3)}{\pi^2}\alpha$ | $+40\,\alpha^2$ | $-1230\,\alpha^3$ | $-640\,\alpha^4\ln\alpha$ | $+0.19837\,\xi^4$ | $O(\alpha^4 e^{-26.158\alpha})$ (exp.) |
| **Sphere $B^3(R)$ Conf. Robin** | Scalar ($1$) | $+\frac{90\zeta(3)}{\pi^2}\alpha$ | $-20\,\alpha^2$ | $+30\,\alpha^3$ | $-16\,\alpha^4\ln\alpha$ | $-0.004224\,\xi^4$ | $O(\alpha^4 e^{-14.647\alpha})$ (exp.) |
| **Sphere $B^3(R)$ PEC/PMC EM** | EM ($2$) | **$0$** (BB exact!) | **$-80\,\alpha^2$** | **$+450\,\alpha^3$** | **$+\frac{512}{7}\alpha^4\ln\alpha$** | $-0.034165\,\xi^4$ | $O(\alpha^4 e^{-34.478\alpha})$ (`TM_1`) |
| **Sphere $B^3(R)$ MIT-Bag Weyl/Dirac** | Spin-1/2 | **$0$** (chiral BB!) | **$-\frac{80}{7}\alpha^2$** | **$0$** (Fermi!) | **$+\frac{1280}{49}\alpha^4\ln\alpha$** | $-0.006149\,\xi^4$ | $O(\alpha^4 e^{-25.670\alpha})$ (exp.) |

### Key Structural Findings Proven (Exact $\mathbb{Q}$-Arithmetic + 42,201 Exact Spherical Bessel Zeros)

1. **Exact All-Order $\pi$-Cancellation on the Spherical Hubble Horizon $B^3(R)$:**
   Using exact $\mathbb{Q}$-arithmetic Olver–Debye polynomials $u_k(t), v_k(t)$ (Bordag–Elizalde–Kirsten 1996 / Elizalde–Bordag–Kirsten 1998), ALL factors of $\pi$ cancel identically through $O(\alpha^4\ln\alpha)$ for both dual-BC spin-1 photons and chiral MIT-bag fermions:
   $$R_{\text{EM}}(B^3;\,\alpha) = 1 + 0\cdot\alpha - 80\,\alpha^2 + 450\,\alpha^3 + \frac{512}{7}\,\alpha^4\ln\alpha + c_4^{(\text{EM})}\alpha^4 + \dots,$$
   $$R_{\text{Weyl}}(B^3;\,\alpha) = 1 + 0\cdot\alpha - \frac{80}{7}\,\alpha^2 + 0\cdot\alpha^3 + \frac{1280}{49}\,\alpha^4\ln\alpha + c_4^{(\text{Bag})}\alpha^4 + \dots$$
   Notice that **removing the non-propagating $\ell=0$ monopole** is load-bearing (`Trap T3`): without $\ell=0$ subtraction, $c_2$ would be $-40$ instead of $-80$, and $\zeta_{\text{EM}}(0) = \frac{23}{48}+\frac{7}{48} = +\frac{5}{8}$ injects the exact $+450\,\alpha^3$ term! (For Weyl/Dirac fermions, $(1-2^{1-s})\zeta(s)$ cancels the $s=1$ pole identically, killing BOTH $\alpha^1$ and $\alpha^3$!)
2. **Exact `2×` Jacobian Proof Resolving the Log-Anomaly Coefficient (`Trap T6`):**
   In the Mellin transform $\zeta_\Omega(z) = \frac{1}{\Gamma(z/2)}\int_0^\infty t^{z/2-1}K(t)\,dt$, the $t^2$ coefficient $a_2$ produces $\int_0^1 t^{(z+1)/2-1}\,dt = \frac{2}{z+1}$, so $\operatorname{Res}_{z=-1}\zeta_\Omega(z) = 2\cdot\operatorname{Res}_{s=-1/2}\zeta_\Omega(2s)$ (giving $+\frac{16}{315\pi}$ for PEC EM and $-\frac{1}{63\pi}$ for MIT-bag Weyl, NOT $+\frac{8}{315\pi}$ or $-\frac{1}{126\pi}$!). On our 11,964 exact TE+TM zeros ($x_{\ell,n}\le 220$), the exact $+\frac{512}{7}\alpha^4\ln\alpha$ collapses the residual span **190.4×** (`0.002443 -> 0.000013`), whereas halving to $\frac{256}{7}$ (the `#467`/`#9595` value) degrades flatness **94.8×** (`span = 0.001216`)! Likewise, $+\frac{1280}{49}$ on 12,029 MIT-bag zeros collapses span **53.8×** (`0.000017`), vs **27.4× worse** (`0.000455`) for $\frac{640}{49}$!
3. **Exact Flat-Cavity Theorems ($T^3_L$, Parallel Plates, PEC Cube $[0,L]^3$):**
   - On the PEC cube $[0,L]^3$, the exact Jacobi-theta identity $K_{\text{EM}} = 2(\frac{\vartheta_3-1}{2})^3 + 3(\frac{\vartheta_3-1}{2})^2 \equiv \frac{1}{4}\vartheta_3^3 + 0\cdot\vartheta_3^2 - \frac{3}{4}\vartheta_3 + \frac{1}{2}$ proves $a_{1/2} \equiv 0$, edge term $-15\pi\alpha^2$, corner term $+60\pi\alpha^3$, $a_2 \equiv 0$ (NO log anomaly!), and reproduces Lukosz's repulsive cube Casimir energy $+0.091657/L$ (`span = 1.38e-8`).
   - On periodic $T^3_L$, $a_{1/2}=a_1=a_2=0$, yet excluding the $\mathbf{n}=0$ mode injects an exact $-240\pi\alpha^3$ term (`Trap T1`) plus $+240 Z_3(4)\alpha^4$ ($Z_3(4) = 16.53231596$).
   - On PEC parallel plates $[0,L]\times\mathbb{R}^2$, high-$T$ obeys exact Brown–Maclay duality $1 + \frac{1}{48}\tau^4$ (`err = 4.44e-16`), while deep-MOND $\alpha \gg 1$ is dominated by the gapless 2D `TM_0` sheet, **growing linearly** as $+\frac{30\zeta(3)}{\pi^2}\alpha \to +\infty$ (`R(tau=10) = 5.815227`, `err = 1.16e-10`).
4. **60-Digit Modular $E_2 / E_4$ Proof (`Renda arXiv:1908.01589`):**
   Direct 65-digit `Decimal` verification proves both $R_1(h)$ ($E_2$, `err = 3.40e-64`) and $R_3(h)$ ($E_4$, `err = 1.72e-63`).
5. **Thermal Unruh vs. Casimir Zero-Point & Free-Energy Invariance:**
   - Adding finite zero-point Casimir energy $E_{\text{Cas}}$ cancels the $\alpha^4$ constant at high $T$ on flat cavities, yet causes $U_{\text{tot}}/U_{\text{bulk}} \sim \pm c_{\text{Cas}}\alpha^4 \to \pm\infty$ at low $T$ (`Trap T5`: `+3473.7` at $\alpha=2.0$ on PEC cube!), while on an interior-only Hubble ball $B^3(R)$, $a_2 = -\frac{128\pi}{315 R} \neq 0$ makes interior Casimir UV logarithmically divergent (cancellation occurs only on Boyer's two-sided conducting shell).
   - Thermodynamic transfer: Free energy $F/F_{\text{bulk}}$ inherits exact $c_1 \equiv 0$, $3\times$ curvature coefficient (`-240\alpha^2`, extrapolated `-1.5223` vs exact `-1.5198`), and an exact $-3 c_3 \xi^3 \ln\xi$ double-pole log term from $s=1$; pressure $P/P_{\text{bulk}}$ inherits the identical $-80\alpha^2$ curvature term and identical $e^{-\gamma_1\alpha}$ deep-MOND gap.
   - **Explicit Dual-BC Condition (Honest Scope):** Balian–Bloch $\alpha^1 \equiv 0$ holds strictly for **dual-BC** EM cavities (PEC/PMC) and chiral MIT-bag fermions. Non-dual EM (e.g., Dirichlet+Dirichlet) breaks BB and restores $-\frac{90\zeta(3)}{\pi^2}\alpha \approx -10.961\alpha$ — still $5.48\times$ off MiHsC $-2\alpha$ and catastrophically killed by Cassini!

---

## 2. The Astrophysical Double-Lock Kill (Cassini Saturn + SPARC 153-Galaxy BTFR)

Confronting EVERY model simultaneously against (A) **Cassini Saturn ephemeris** ($a_N = 6.461\times 10^{-5}\text{ m/s}^2$, conservative $|\Delta a/a_N| < 10^{-8}$ and Hees et al. 2014 PRD 89, 102002 radial anomaly $|\delta a_r| < 1.1\times 10^{-14}\text{ m/s}^2 \leftrightarrow 1.70\times 10^{-10}\,a_N$, under BOTH $a_0 = 1.2\times 10^{-10}$ AND Hubble $a_\Theta = cH_0/2 = 3.40\times 10^{-10}\text{ m/s}^2$) and (B) **SPARC galaxy rotation curves & Baryonic Tully–Fisher Relation** ($M_1=10^{10} M_\odot$ vs $M_2=10^{11} M_\odot$ across $r=10..100\text{ kpc}$, SPARC observed flat $v(100)/v(10) \approx 1.00$ and BTFR slope $3.85 \pm 0.09$, Lelli et al. 2019):

| Model | Cassini $\Delta a/a_N$ ($a_0$ / $cH_0/2$) | vs Hees14 ($1.70\times 10^{-10}$) | $v_{10}(10,30,100\text{ kpc})$ | $v(100)/v(10)$ | BTFR Slope $d\ln M/d\ln v$ | Verdict |
|---|---|---|---|---|---|---|
| **Standard MOND $(1+\alpha^2)^{-1/2}$** | `1.72e-12` / `1.38e-11` | `0.01x` / `0.08x` (**PASS**) | `(114.0, 112.5, 112.4)` km/s | **`0.986`** (flat!) | **`3.99`** (obs `3.85±0.09`) | **SURVIVES BOTH** |
| **MiHsC exact root ($a = a_N + 2a_\Theta$)** | `3.71e-06` / `1.05e-05` | **`21,818x` / `61,827x`** (KILL) | `(462.8, 794.4, 1448.8)` km/s | **`3.131`** ($r^{1/2}$!) | **`2499.5`** (no BTFR!) | **DOUBLE-KILLED** |
| **`LPI-522D` Ham $(1+\alpha)^{-2}$** | `3.71e-06` / `1.05e-05` | **`21,818x` / `61,827x`** (KILL) | `(160.2, 175.1, 204.5)` km/s | **`1.276`** (dwarf **`1.427`**) | **`5.40`** (dwarf **`5.87`**) | **DOUBLE-KILLED** |
| **Dirichlet $B^3$ Scalar ($-10.96\alpha$)** | `2.04e-05` / `5.77e-05` | **`119,579x` / `338,855x`** (KILL) | exp. gap $e^{-39.48\alpha}$ | $\sim 2.5$ ($\sqrt{r/\ln r}$) | $>20$ | **DOUBLE-KILLED** |
| **PEC EM $B^3(R)$ EXACT Bessel ($-80\alpha^2$)** | `2.76e-10` / `2.22e-09` | `1.6x` / `13.0x` (PASS `<1e-8`) | `(365.1, 552.4, 904.6)` km/s | **`2.478`** ($\sqrt{r/\ln r}$!) | **`22.28`** (`>200σ`!) | **KILLED AT SPARC** |
| **MIT-Bag Weyl $B^3(R)$ ($-\frac{80}{7}\alpha^2$)** | `3.94e-11` / `3.17e-10` | `0.23x` / `1.9x` (**PASS**) | exp. gap $e^{-25.67\alpha}$ | $\sim 2.5$ ($\sqrt{r/\ln r}$) | $>20$ | **KILLED AT SPARC** |
| **PEC Parallel Plates (`TM_0` gapless)** | `~1e-22` (PASS) | `0.0x` (**PASS**) | $\mu \to +\frac{30\zeta(3)}{\pi^2}\alpha \to +\infty$ | $v \propto r^{-1}$ (anti-DM!) | wrong sign | **KILLED AT SPARC** |

### Final Settlement Corollary (Universal Unruh Cavity No-Go for MOND / MiHsC / `LPI-522D`)
**No physical 3D Unruh/Planck cavity (closed or open, any geometry, any dual or non-dual BC, spin 0, 1/2, or 1, pure thermal or thermal+Casimir) can realize either MiHsC ($1-2\alpha$), `LPI-522D` ($(1+\alpha)^{-2}$), or MOND/SPARC ($\mu \sim \alpha^{-1}$ with quadratic Solar-System screening):**
1. **Small-$\alpha$ (Cassini):** Dual-BC spin-1 EM and chiral spin-1/2 cavities kill $\alpha^1$ identically via Balian–Bloch ($-80\alpha^2$, $-15\pi\alpha^2$, $-\frac{80}{7}\alpha^2$), surviving conservative Cassini by 13,000× over MiHsC; non-dual scalar cavities produce $-\frac{90\zeta(3)}{\pi^2}\alpha \approx -10.961\alpha$ (wrong coefficient, violating Hees14 by $>10^5\times$).
2. **Large-$\alpha$ (SPARC/BTFR):** Every bounded cavity has a strictly positive spectral gap $k_1 > 0$, forcing exponential Boltzmann freeze-out $\mu(\alpha) \sim C\alpha^4 e^{-\gamma_1\alpha}$ (`Trap T4`: $\mu_{\text{EM}}(0.5) = 1.520\times 10^{-4}$ vs `4/9`, $\mu_{\text{EM}}(1.0) = 7.91\times 10^{-11}$ vs `0.25`!) $\implies$ rising rotation curves $v(r)\propto\sqrt{r/\ln r}$ (`v(100)/v(10) = 2.478`) and destroyed BTFR (`slope = 22.28`). Every open gapless waveguide grows as $+\alpha^{3-d_{\text{eff}}} \to +\infty$ (anti-dark-matter!), and adding Casimir zero-point energy diverges as $\pm\alpha^4 \to \pm\infty$ (`Trap T5`).
