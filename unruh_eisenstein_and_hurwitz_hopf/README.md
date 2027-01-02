# Unruh–Casimir Modular Obstructions, RGBV Null Cones, and Hurwitz–Hopf Metallic Crossings

This bundle collects exact, machine-checkable results on (1) general-dimension Unruh–Casimir mode sums and horizon-ratio $\alpha$ flow laws, and (2) RGBV Cartan spinor metrics, Hurwitz–Hopf division-algebra lifts, and metallic-mean quartic curves.

All verifiers are pure Python standard library (`int`, `fractions.Fraction`, `hashlib`, `json`, `math`, `itertools`, `sys`), run offline on CPU with `WEIGHTS=0` (no learned model weights, no GPU, no network, no file I/O), and use **zero bare `assert` statements**: every claim is recorded in an explicit check/trap ledger that returns exit code `0` only when every exact check and every negative-control trap passes, and `1` otherwise.

## Status labels

- **Proved symbolically and checked exactly in rational arithmetic:** polynomial-ring identities in $\mathbb{Q}[x_0,\dots,x_{k-1}]$ and $\mathbb{Q}(\sqrt{D})$, symbolic Bernoulli Euler–Maclaurin support for $D = 1..7$, exact integer lattice inclusion–exclusion, exact rational power-series ODE identities to degree $12$, exact Diophantine solution enumeration, and exact Bareiss / Rogers–Stieltjes Hankel determinants.
- **Proved by rigorous rational interval arithmetic (no floats):** modular S-duality identities $F_d(\beta)$ and $F_{\text{Renda}}(\beta)$ certified inside strict rational lower/upper brackets (with explicit geometric-tail bounds on truncated sums), rotation-curve brackets, and unequal-mass root brackets.
- **Review status:** self-contained exact replay provided; not yet independently reviewed by an external person. Public prior art is cited inline in the manuscripts (`arXiv:1610.06787`, `arXiv:1908.01589`, `arXiv:2411.19864`, `arXiv:2606.02150`, `Zenodo 18664801`, OEIS `A289315`, OEIS `A355350`).

## Key results

### 1. General-Dimension Unruh–Casimir Modular Obstruction ($D = 1..7$)

Let $S_d(\beta) = \sum_{n=1}^{\infty} \frac{n^d}{e^{\beta n}-1}$ and $F_d(\beta) = S_d(\beta) / \big(d!\,\zeta(d+1)/\beta^{d+1}\big)$. Exact Eisenstein $E_{2k}$ S-duality and symbolic Bernoulli Euler–Maclaurin support prove:

- **$D = 1$ (quasimodular $E_2$) is the unique odd dimension retaining a linear $O(\beta)$ term:**
  $$F_1(\beta) = 1 - \frac{3b}{\pi^2} + \frac{b^2}{4\pi^2} - 24\sum_{m=1}^{\infty}\sigma_1(m)e^{-4\pi^2 m/b} \qquad (b = \beta).$$
  The anomaly exists solely because $E_2$ is quasimodular ($g_1(0) = \lim_{x\to0} x/(e^x-1) = 1$, whereas $g_d(0)=0$ for all $d \ge 2$); omitting $-3b/\pi^2$ breaks S-duality by $> 0.25$ at $b = 1$. For even $D = 2, 4, 6$ the expansion starts at $O(\beta^D)$ ($\beta^2, \beta^4, \beta^6$), never $O(\beta)$.
- **For all odd $D = 2k-1 \ge 3$ ($E_{2k}$ truly modular, $k \ge 2$), $O(b^1), \dots, O(b^D)$ and all higher perturbative Euler–Maclaurin terms $O(b^{D+2}), \dots$ vanish identically:**
  $$F_{2k-1}(b) = 1 - (-1)^k\left(\frac{b}{2\pi}\right)^{2k} - \frac{4k}{B_{2k}}\sum_{m=1}^{\infty}\sigma_{2k-1}(m)e^{-4\pi^2 m/b}.$$
  For odd $d \ge 3$, $g_d(x) = \frac{x^d}{e^x-1}$ has a **unique** odd Taylor power $-\frac{1}{2}x^d$, killing every other odd perturbative order to all orders. At **$D = 5$ ($E_6$, $k=3$) the sign flips positive**: $F_5(b) = 1 + \frac{b^6}{64\pi^6} + \frac{12}{B_6}\sum_m \sigma_5(m)e^{-4\pi^2 m/b}$ gives $F_5(2) > 1.001$, strictly *above* continuum (`F_5(2)` bracket lower bound `211039/210820`), opposite to linear-depletion intuition.
- **3D box Balian–Bloch cancellation refutes literal 3+1D EM Unruh power laws:** on $[0,L]^3$, exact lattice inclusion–exclusion gives $\mathrm{Dir} = \tfrac{1}{8}(P_3 - 3P_2 + 3P_1)$, $\mathrm{Neu} = \tfrac{1}{8}(P_3 + 3P_2 + 3P_1)$, so electromagnetic radiation (`TE+TM = Dir + Neu = (P_3 + 3 P_1)/4`) **cancels the linear $P_2$ area term identically** ($a_{1/2}^{\mathrm{EM}} = 0$), leaving zero $O(\tilde\beta)$ term and a **positive** edge term $+\frac{15}{4\pi^3}\tilde\beta^2$. (Only scalar Dirichlet has a negative linear term $-\frac{45\zeta(3)}{\pi^4}\tilde\beta$, while Neumann has $+\frac{45\zeta(3)}{\pi^4}\tilde\beta$; periodic $T^3$ starts at $O(\beta^4)$; a 3D Rindler IR cutoff $\int_0^\epsilon \frac{x^3}{e^x-1}dx$ is cubic $\frac{\epsilon^3}{3} - \frac{\epsilon^4}{8} + \dots$.)
- **Refutation as literal 3+1D EM Unruh cavity mode-sums:** linear $1-2\alpha$ and Hamiltonian $(1+\alpha)^{-2} = 1 - 2\alpha + O(\alpha^2)$ carry nonzero linear depletion that cancels identically for EM ($\mathrm{TE}+\mathrm{TM}$). Quadratic $1-\alpha^2$ (and Brodie $1-4\alpha^2$) and MOND $(1+2\alpha)^{-1} = 1 - 2\alpha + O(\alpha^2)$ likewise fail: in the $S^3$ conformal / Renda discrete Unruh blackbody sum (weight-4 $E_4$ S-duality, Section 3 of the RGBV report) **$O(\beta)$, $O(\beta^2)$, and $O(\beta^3)$ all vanish** and the leading term is negative quartic,
  $$F_{\text{Renda}}(\beta) = \frac{15\beta^4}{\pi^4}\sum_{n\ge1}\frac{n^3}{e^{\beta n}-1} = 1 - \frac{\beta^4}{16\pi^4} + 240\sum_{m\ge1}\sigma_3(m)e^{-4\pi^2 m/\beta},$$
  while in the flat PEC EM box the surviving quadratic edge term is strictly *positive*, not negative.

### 2. Horizon-$\alpha$ RG Flow Falsifications

All linear-matching horizon laws unify under the exact ODE $f'(\alpha) = -2 f(\alpha)^q$, $f(0)=1$, whose solution $f_q(\alpha) = (1 + 2(q-1)\alpha)^{-1/(q-1)}$ ($p = \frac{1}{q-1}$) is verified by formal power series to degree $12$:

- $q = 0$: linear $1 - 2\alpha$ (MiHsC), hitting $0$ at $\alpha = 1/2$ and $-1$ at $\alpha = 1$ (Brodie $1 - 4\alpha^2$ misses $O(\alpha)$ entirely and hits $-3$ at $\alpha = 1$).
- $q = 3/2$: Hamiltonian $(1+\alpha)^{-2}$ ($p = 2$), value $4/9$ at $\alpha = 1/2$ and $1/4$ at $\alpha = 1$.
- $q = 2$: Simple MOND / $[0/1]$ Padé $(1+2\alpha)^{-1}$ ($p = 1$), value $1/2$ at $\alpha = 1/2$ and $1/3$ at $\alpha = 1$. (Also $q = 1 \Rightarrow e^{-2\alpha}$ satisfies the ODE.)

Three exact falsifications of the Hamiltonian $(1+\alpha)^{-2}$ law as a galaxy-rotation / local modified-inertia law:

1. **Flat rotation curves hold uniquely at $p = 1$ ($q = 2$):** solving $f(a_*/a)a = GM/r^2$ gives $v(r) \propto r^{\frac{p-1}{2(p+1)}}$ and $M \propto v^{2(p+1)}r^{1-p}$. Asymptotic flatness plus baryonic Tully–Fisher $M \propto v^4$ select $p=1$ uniquely. The Hamiltonian $p=2$ law produces **rising curves $v \sim r^{1/6}$**: exact rational brackets give $v_H^2(10^6) \in (100, 101)$ and $v_H^2(10^9) \in (1000, 1001)$, versus flat $v_{\text{MOND}}^2(10^6) \in (1.41421, 1.41423)$ (a $>70\times$ excess in $v^2$).
2. **Canonical conformal instability (zero circular orbits for $\alpha \ge 1$):** for $H = \frac{(1+\alpha(r))^2}{2m_0}(p_r^2 + p_\phi^2/r^2) - \frac{GMm_0}{r}$ with $\alpha(r) = a_* r^2/(GM)$, the centrifugal derivative is $\frac{d}{dr}\big(\frac{(1+\alpha)^2}{r^2}\big) = \frac{2(\alpha^2-1)}{r^3}$, giving $v^2/v_N^2 = \frac{(1+\alpha)^3}{1-\alpha} \to +\infty$ as $\alpha \to 1^-$ and **zero circular orbits for all $\alpha \ge 1$**.
3. **Unequal-mass momentum non-conservation:** local modified inertia $F = m_i(|a|)a$ violates Newton's third law. At $m_1=1, m_2=2, F=1, a_*=1$, exact root brackets $a_1 \in (2.14, 2.15)$ and $a_2 \in (1.43, 1.44)$ yield $dP/dt = m_1 a_1 - m_2 a_2 < -0.71 \ne 0$ (a consistent theory requires a field-level AQUAL-type Lagrangian, not local inertial rescaling).

### 3. RGBV Cartan Null Cone & Hurwitz–Hopf Metallic-Mean Crossing

- **Exact Cartan/Pauli/Stokes/Hopf/$\mathrm{SL}(2,\mathbb{C})$/Berry recovery:** for $\psi = (x,y)^T \in \mathbb{C}^2$, $(G,R,V,B) = (\psi^\dagger I\psi, \psi^\dagger\sigma_1\psi, \psi^\dagger\sigma_2\psi, \psi^\dagger\sigma_3\psi)$ satisfies $G^2 - R^2 - V^2 - B^2 = 0$ identically in $\mathbb{Q}[x_r,x_i,y_r,y_i]$, exact $U(1)$ Hopf fiber invariance on $S^3 \to S^2$, exact $\mathrm{SL}(2,\mathbb{C}) \to \mathrm{SO}^+(1,3)$ Lorentz boosts, and exact Berry curvature $\mathbf{n}\cdot(\partial_u\mathbf{n}\times\partial_v\mathbf{n}) = \frac{4}{(1+u^2+v^2)^2} = 2|F_{\text{Berry}}|$ ($c_1 = -1$).
- **Two exact structural boundaries:**
  - **$SU(3)$ Gell-Mann fails quadratic-only metrics without cubic $\operatorname{Tr}(\rho^3)$:** pure states of $\mathbb{C}^3$ form $\mathbb{CP}^2$ (real dim $4$ inside $S^7 \subset \mathbb{R}^8$). Negating $n_8$ on $|e_1\rangle$ preserves the quadratic Casimir $\operatorname{Tr}(\rho^2)=1$ ($\|\vec n\|^2 = 4/3$, same $S^7$) yet gives $\operatorname{Tr}(\rho^3) = 5/9 \ne 1$ and an unphysical eigenvalue $-1/3$.
  - **Dirac Fierz $J^2 = S^2 + P^2$ needs two opposite-chirality spinors:** a single RGBV is null ($j^2=0$). $J^\mu = j_L^\mu + j_R^\mu = (G_1+G_2, -R_1+R_2, -V_1+V_2, -B_1+B_2)$ satisfies $J^2 = (\bar\Psi\Psi)^2 + (i\bar\Psi\gamma^5\Psi)^2$ identically, whereas same-chirality addition fails $S^2+P^2$ and yields the symplectic Majorana invariant $4|x_1y_2 - y_1x_2|^2$.
- **Hurwitz Diophantine separation across $d = 1, 2, 4, 8$:** the component-locked Hurwitz–Hopf lift gives $G^4 - s^2 G^2 - d s^2 = 0 \implies G^2 = \sqrt{d}\,s\,\delta_{s/\sqrt{d}}$ ($\delta_s = \frac{s+\sqrt{s^2+4}}{2}$, norm $-1$). Integer $G^2$ solutions ($s^2 + 4d = m^2$) separate all four division algebras $\mathbb{K} \in \{\mathbb{R},\mathbb{C},\mathbb{H},\mathbb{O}\}$:
  - $d = 1$ ($\mathbb{R}$): $\varnothing$ (always irrational);
  - $d = 2$ ($\mathbb{C}$, $S^3 \to S^2$): $s = 1 \Rightarrow G^2 = 2$;
  - $d = 4$ ($\mathbb{H}$, $S^7 \to S^4$): $s = 3 \Rightarrow G^2 = 12$;
  - $d = 8$ ($\mathbb{O}$, $S^{15} \to S^8$): $s = 2 \Rightarrow G^2 = 8$ and $s = 7 \Rightarrow G^2 = 56$.
- **Non-associativity obstruction on octonionic Hopf $S^7$:** gauge-invariant $|W|G = s$, $|B| = s$ crossings preserve $G^2 = s\delta_s$ on $S^{d-1}$ with exact left $U(1)$ ($\mathbb{C}$) and $\operatorname{Sp}(1)$ ($\mathbb{H}$) invariance of $\mathbf{W} = 2\bar q_1 q_2$, but fail for $\mathbb{O}$: unit-octonion left multiplication on $S^7$ preserves $G, B, |\mathbf{W}|^2$ by norm multiplicativity yet **mutates $\mathbf{W}$** by non-associativity, so $S^{15} \to S^8$ has no left $S^7$ group fiber action.
- **Curve unification and $\tau_B$ Lucas–Lehmer bridge:** $GB = \pm 1$ ($x^4 - y^4 = \pm 1$) and the Lamé squircle $x^4+y^4 = s$ are distinct quartics (`Trap T4`), yet unifying via $u = \frac{s^2+2}{2}$ gives the exact quadratic-field identity $G_{\text{sq}}^2\big(\frac{s^2+2}{2}\big) = \delta_s^2 = \lambda_+(\tau_{s^2})$, where $\lambda^2 - (B+2)\lambda + 1 = 0$ at $B = s^2$. At $d=2, s=2$ ($B = \kappa^2 = 2$), $\lambda_+(\tau_2) = 2 + \sqrt{3}$ generates the Mersenne Lucas–Lehmer sequence $[4, 14, 194, 37634, 1416317954]$ ($31 \mid S_3$, $127 \mid S_5$), and $x^2 - 3y^2 \equiv -1 \pmod 3$ has no solution (no norm $-1$ unit in $\mathbb{Q}(\sqrt{3})$, forcing $\sqrt{\lambda_+}$ into $\mathbb{Q}(\sqrt{2},\sqrt{3})$).

### Companion Part B certified by the Unruh verifier

`GENERAL_DIMENSION_UNRUH_CASIMIR_OBSTRUCTION.md` and `verify_eisenstein_unruh_obstruction.py` also carry the complete companion Multi-Fermat $P_F$ results (Part B): Model I (edge-forbidding Dynkin $A_F$) vs Model II (vertex-forbidding $A_{F-1}$, golden Lucas $L_w = [4,11,29,76,\dots]$ at $F=5$), exact Hankel rank $(F-1)/2$ collapse, Multi-Fermat sector dichotomy converging to $1/[2^{r+1}]_B$ on the unique $L \equiv 0 \pmod{2^{r+1}}$ sector, simultaneous Fishburn recurrence modulo $M_r(B) = \prod_{j=0}^r F_j(B) = [2^{r+1}]_B$ (OEIS `A289315`), and the exact LTE Multi-Fermat Hankel valuation law $v_p(\det H_n(B)) = 3\sum_{t\ge1}(n - t\,2^{j+1})(v_p(F_j(B)) + v_p(t))$ (traps certify non-LTE failure $27 \ne 30$ at $B=2, n=7, p=3$ and $m=8$ failure mod $257$).

## Files

| File | Contents | Verification |
|---|---|---|
| `RGBV_HURWITZ_HOPF_AND_HORIZON_AUDIT.md` | RGBV null-cone isomorphisms & obstructions, metallic-mean quartic bridges, Hurwitz–Hopf lifts, horizon-$\alpha$ RG flow falsifications, $E_4$ modular S-duality | Document (all algebra re-checked by the RGBV verifier) |
| `GENERAL_DIMENSION_UNRUH_CASIMIR_OBSTRUCTION.md` | General-dimension Unruh–Casimir modular obstruction ($D=1..7$), 3D box Balian–Bloch EM cancellation, plus companion Part B Multi-Fermat / Fishburn theorems | Document (all formulas re-checked by the Unruh verifier) |
| `verify_rgbv_metallic_horizon.py` | Pure-stdlib exact oracle for RGBV/Lie/Fierz/Hopf/Hurwitz and horizon-$\alpha$ / $E_4$ claims | `18/18` checks, `8/8` traps, exit `0` |
| `verify_eisenstein_unruh_obstruction.py` | Pure-stdlib exact oracle for Unruh–Casimir $D=1..7$, Balian–Bloch, and Part B Multi-Fermat / Fishburn claims | `12/12` checks, `6/6` traps, exit `0` |
| `README.md` | This overview and replay instructions | — |

## Replay (3 modes, byte-identical stdout)

Run from this directory (`unruh_eisenstein_and_hurwitz_hopf/`) with Python 3 (tested on CPython 3.14; uses only standard-library `Fraction` arithmetic and `hashlib`). `WEIGHTS=0` is exported per repository convention:

```sh
export WEIGHTS=0
export PYTHONDONTWRITEBYTECODE=1

# Verifier 1: RGBV, Hurwitz-Hopf, and horizon alpha
python3 -I -B verify_rgbv_metallic_horizon.py
python3 -I -O -B verify_rgbv_metallic_horizon.py
python3 -I -B -W error verify_rgbv_metallic_horizon.py

# Verifier 2: general-dimension Unruh-Casimir obstruction and Multi-Fermat bridge
python3 -I -B verify_eisenstein_unruh_obstruction.py
python3 -I -O -B verify_eisenstein_unruh_obstruction.py
python3 -I -B -W error verify_eisenstein_unruh_obstruction.py
```

All six runs exit with code `0`, emit no warnings (including under `-W error`), and produce byte-identical stdout within each verifier (`cmp` equal across all three modes). Measured digests at packaging time:

| Verifier | File `sha256` | Byte-identical stdout `sha256` | `payload_sha256_12` |
|---|---|---|---|
| `verify_rgbv_metallic_horizon.py` | `cb5d9e68bdb69fb11e50c5625adbe7fa0f0f27c8b7c855cd5e9ed49546230544` | `8e1c279de79419d6ec4775d0f13c7817506d51d0c5b84971a1777fa983480cb1` | `f665589f3b70` |
| `verify_eisenstein_unruh_obstruction.py` | `29c9306b9fbfcf70c22a7b279a5647e5f336b90f6170ea770b244a004d453a49` | `b9b396ffdc077bb62df1ba3aa90f72ffb0d4e48bcf997b632ba99f4db494d4bc` | `9063a4560d2d` |

## Licence

Same repository licences as the root: Apache License 2.0 for `*.py` code and Creative Commons Attribution 4.0 International for text (`*.md`).
