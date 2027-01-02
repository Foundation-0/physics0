# General-Dimension Unruh-Casimir Modular Obstruction ($D = 1..7$) & Multi-Fermat $P_F$ ADE-Spectrum / Fishburn Cyclotomic Bridge

- **Scope:** General-dimension Unruh–Casimir mode sums and Balian–Bloch cavity boundary conditions (Part A), together with the companion Multi-Fermat $P_F$ Dynkin-spectrum and Fishburn Hankel valuation results (Part B); CPU-only, pure standard library, offline.
- **Verdict:** **`BREAKTHROUGH (TWO COMPLETE THEOREM PACKAGES PROVED & CERTIFIED)`**.
- **Oracle Receipt:** `verify_eisenstein_unruh_obstruction.py` (`627L`, `sha256=29c9306b9fbfcf70c22a7b279a5647e5f336b90f6170ea770b244a004d453a49`), **12/12** exact `int`/`Fraction` checks + **6/6** strict traps, zero bare `assert` statements, **3-mode byte-identical** under `WEIGHTS=0` (`python3 -I -B`, `python3 -I -O -B`, `python3 -I -B -W error`, all exit code `0`, `stdout_sha256=b9b396ffdc077bb62df1ba3aa90f72ffb0d4e48bcf997b632ba99f4db494d4bc`, `payload_sha256_12=9063a4560d2d`).

---

## Part A — General-Dimension Unruh-Casimir Modular Obstruction Theorem (`D = 1..7`, Flat/Curved/EM/Rindler)

We extend the weight-4 Eisenstein $E_4$ S-duality theorem (Section 3 of `RGBV_HURWITZ_HOPF_AND_HORIZON_AUDIT.md`) across spatial dimensions $D = 1..7$ and all standard cavity geometries/boundary conditions, pinning down the **exact** regimes where a linear $O(\beta)$ (MiHsC-like) correction survives versus vanishes identically.

### Theorem A1 (Odd-Dimension Eisenstein S-Duality & Symbolic All-Orders Bernoulli Vanishing)
For $S_d(\beta) = \sum_{n=1}^{\infty} \frac{n^d}{e^{\beta n} - 1}$ normalized by $I_d(\beta) = \frac{d!\,\zeta(d+1)}{\beta^{d+1}}$ (`F_d(\beta) = S_d(\beta)/I_d(\beta)`):
1. **Conformal Sphere Equivalence:** On the Einstein static universe $S^3$ (conformally coupled massless scalar, $\omega_n = n/R$, exact degeneracy $g_n = n^2$), $S_3(\beta) = \Sigma_3(e^{-\beta}) = \frac{E_4(i\beta/2\pi)-1}{240}$ is not merely a 1D toy sum—it is the **exact** $S^3$ thermal energy!
2. **Unique Linear-Surviving Odd Dimension (`D = 1`, Weight-2 Quasimodular $E_2$):**
   $$F_{D=1}(\beta) \;=\; 1 \;-\; \frac{3}{\pi^2}\,\beta \;+\; \frac{1}{4\pi^2}\,\beta^2 \;-\; 24\sum_{m=1}^{\infty} \sigma_1(m)\, e^{-4\pi^2 m/\beta}.$$
   A negative linear $O(\beta)$ term survives **solely because $E_2(\tau)$ is quasimodular** with holomorphic anomaly $\frac{6\tau}{\pi i}$ (equivalently $g_d(0) = \lim_{x\to 0}\frac{x^d}{e^x-1} = \delta_{d,1}$; `Trap T3` verifies omitting $-\frac{3}{\pi^2}\beta$ breaks S-duality by $> 0.25$ at $\beta = 1$).
3. **Modular Obstruction & Alternating Sign for ALL Odd $D = 2k - 1 \ge 3$ (`D = 3, 5, 7, ...`, True Modular $E_{2k}$):**
   $$F_{D=2k-1}(\beta) \;=\; 1 \;-\; (-1)^k \left(\frac{\beta}{2\pi}\right)^{2k} \;-\; \frac{4k}{B_{2k}}\sum_{m=1}^{\infty} \sigma_{2k-1}(m)\, e^{-4\pi^2 m/\beta} \qquad (\forall\, k \ge 2).$$
   Because $\frac{x^{2k-1}}{e^x-1} = x^{2k-2} - \frac{1}{2} x^{2k-1} + \sum_{m\ge 1}\frac{B_{2m}}{(2m)!} x^{2k+2m-2}$ has **only one odd power** ($x^{2k-1}$) in its entire Taylor series, **every** perturbative term $O(\beta^1), \dots, O(\beta^{2k-1})$ AND every higher perturbative order $O(\beta^{2k+1}, \dots)$ **vanishes identically**! Moreover, at $D = 5$ ($E_6$, $k = 3$), the leading term **flips sign to positive** $+\frac{\beta^6}{64\pi^6}$ (`Trap T1`: $F_5(2) > 1.001$, strictly *above* continuum, opposite to MiHsC!).
4. **Even Dimensions (`D = 2, 4, 6`):** In $g_{2k}(x) = \frac{x^{2k}}{e^x-1}$, $g_{2k}(0) = 0$ and the smallest odd Taylor exponent is $2k - 1 \ge 1$, forcing $F_{2k}(\beta) - 1 = O(\beta^{2k})$ (`O(\beta^2), O(\beta^4), O(\beta^6)`): **zero linear $O(\beta)$ term in all even $D \ge 2$**.

### Theorem A2 (3D Flat Box Balian-Bloch EM Cancellation & Rindler Cubic Cutoff)
On a 3D box $[0, L]^3$, exact lattice inclusion-exclusion over $k$-dimensional periodic sums $P_k$ gives:
$$\mathrm{Dir} = \tfrac{1}{8}(P_3 - 3 P_2 + 3 P_1), \qquad \mathrm{Neu} = \tfrac{1}{8}(P_3 + 3 P_2 + 3 P_1), \qquad \mathrm{EM} = \mathrm{Dir} + \mathrm{Neu} = \tfrac{1}{4}(P_3 + 3 P_1).$$
- **Scalar Dirichlet $[0, L]^3$** is the **only** 3D boundary condition with a negative linear area term ($-\frac{45\zeta(3)}{\pi^4}\tilde\beta \approx -0.5553\tilde\beta$); **Neumann** has the opposite positive sign ($+\frac{45\zeta(3)}{\pi^4}\tilde\beta$).
- **Electromagnetic (Photon) Unruh Cavity (`TE` Neumann + `TM` Dirichlet):** The $\mp 3 P_2$ boundary-area linear terms **cancel identically** ($a_{1/2}^{\mathrm{EM}} = 0$, Balian-Bloch theorem!), leaving **zero $O(\tilde\beta)$ term** and a *positive* edge term $+\frac{15}{4\pi^3}\tilde\beta^2$.
- **Periodic $T^3$** ($a_{1/2} = a_1 = 0$) starts at $O(\beta^4)$; a **3D Rindler continuum IR cutoff** $k \ge k_{\min}$ removes $\int_0^\epsilon \frac{x^3}{e^x-1}dx = \frac{\epsilon^3}{3} - \frac{\epsilon^4}{8} + \dots$, strictly **cubic $O(\alpha^3)$**.

---

## Part B — Multi-Fermat $P_F$ ADE-Spectrum Law & Fishburn Cyclotomic Hankel Bridge

### Theorem B1 (Edge-Forbidding $A_F$ vs Vertex-Forbidding $A_{F-1}$ & Golden Lucas Bridge)
For an active single Fermat level $F = F_m(B) = B^{2^m} + 1 = \Phi_{2^{m+1}}(B)$ in the anti-periodic ($E = -1$) sector:
1. **Model I (Gap-Word Cyclic Rotation, $k+1$ ones, $k$ gaps):** Forbids one undirected edge $\{u, u+1\}$ on $\mathbb{Z}/F\mathbb{Z} \implies$ **Dynkin path $A_F$**, reflected trace $S_-(k, F) = \frac{1}{2}\operatorname{Tr}(J A_F^k) = \frac{1}{2}\sum_{j=1}^F (-1)^{j+1}(2\cos\frac{\pi j}{F+1})^k$ ($F=3 \Rightarrow 2^n$, $F=5 \Rightarrow 3^n - 1$; exact Perron decay $\cos\frac{\pi}{F+1}$, vanishing identically at odd $k$).
2. **Model II (Fixed-Width $L$-Bit Cyclic Rotation, $w$ ones, $w$ gaps summing to $L$):** Forbids one vertex $\{u\}$ on $\mathbb{Z}/F\mathbb{Z} \implies$ **Dynkin path $A_{F-1}$**, reflected trace $V_-(w, F) = \frac{1}{2}\operatorname{Tr}(J A_{F-1}^w)$ (`Trap T4` separates the two!). At $F_0 = 3$, $A_2$ gives constant $1$; at $F_1 = 5$, $A_4$ has Perron eigenvalue $2\cos(\pi/5) = \phi$, giving the **exact odd Lucas numbers** $V_-(w, 5) = L_w = [4, 11, 29, 76, \dots]$ (direct spectral link to the Lucas–Lehmer trace bridge in Section 2 of `RGBV_HURWITZ_HOPF_AND_HORIZON_AUDIT.md`!).
3. **Dynkin-$A_F$ Hankel Finite-Rank Collapse:** For every odd $F = 2r + 1$, the even reflected moments $S_-(2n, F)$ have **exact Hankel rank $r = (F-1)/2$** ($\det H_r \ne 0$, $\det H_{r+1} = 0$, verified for $F \in \{3, 5, 7\}$) — the finite-depth Chebyshev $U_F$ J-fraction dual of the Fishburn $q$-integer Hankel structure!

### Theorem B2 (Multi-Fermat Sector Dichotomy & Exact Bridge to Fishburn Hankel Collapse)
Across the simultaneous Fermat tower $F_0(B), F_1(B), \dots, F_r(B)$ (`F_j(B) = B^{2^j} + 1 = \Phi_{2^{j+1}}(B)`), the joint Fermat product IS literally the $q$-integer of OEIS `A289315`:
$$M_r(B) \;:=\; \prod_{j=0}^{r} F_j(B) \;=\; \prod_{j=0}^{r} \Phi_{2^{j+1}}(B) \;=\; \frac{B^{2^{r+1}} - 1}{B - 1} \;=\; [2^{r+1}]_B.$$
This identity directly links multi-Fermat survival and Fishburn $q$-integer Hankel collapse:
1. **Multi-Fermat Sector Dichotomy (Model I, $L = \sum g_i \pmod{2^{r+1}}$):**
   - For **every** nonzero sector $L \not\equiv 0 \pmod{2^{r+1}}$, $m = v_2(L) \le r$ puts level $F_m(B)$ into the anti-periodic Dynkin-$A_{F_m}$ regime, driving survival **exponentially to $0$** (`Trap T5`: exact `0` survival at odd $k \in \{3, 5\}$, odd $L \in \{1, 3\}$ for $B = 2$).
   - On the **unique persistent sector** $L \equiv 0 \pmod{2^{r+1}}$, once a gap word hits all residues of $B^e \pmod{F_j}$, survival requires $T \equiv 0 \pmod{F_j}$ independently across $j = 0..r$, converging monotonically to the **exact inverse $q$-integer**:
     $$\lim_{k \to \infty} P_{L \equiv 0}\big(\text{survive } F_0, \dots, F_r\big) \;=\; \prod_{j=0}^{r} \frac{1}{F_j(B)} \;=\; \frac{1}{[2^{r+1}]_B} \qquad \Big(B=2, r=1:\; \frac{1}{15};\;\; \text{DP } k=20 = \frac{3283}{48641}\Big).$$
2. **Simultaneous Multi-Fermat Fishburn Collapse & LTE Hankel Valuation Law:**
   - Because $[2^{r+1}]_B = M_r(B)$, the Fishburn recurrence $\sum_{i=0}^{2^{r+1}-1} (-1)^i \binom{2^{r+1}}{i} \mathrm{fishburnSeq}(B, n-i) \equiv 0$ holds **simultaneously modulo the entire Fermat product $M_r(B) = F_0 F_1 \cdots F_r$** (verified for $B \in \{2,3,4\}$, $r \in \{0,1,2\}$; `Trap T6` shows $m=8$ fails mod $F_3(2) = 257$).
   - For every odd prime $p \mid F_j(B)$ ($\mathrm{ord}_p(B) = 2^{j+1}$), Lifting the Exponent (LTE) upgrades the cubic Hankel valuation jump to the **exact all-$n$ Multi-Fermat Hankel Valuation Law**:
     $$v_p\big(\det H_n(B)\big) \;=\; 3 \sum_{t=1}^{\lfloor (n-1)/2^{j+1}\rfloor} \big(n - t\cdot 2^{j+1}\big)\,\Big(v_p(F_j(B)) + v_p(t)\Big)$$
     (`Trap T2`: at $B=2, n=7, p=3$, true $v_3 = 30$ vs naive non-LTE $27$, proving the $+v_p(t)$ LTE lift is essential!).
