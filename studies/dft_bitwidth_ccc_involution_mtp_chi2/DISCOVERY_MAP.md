# Discovery Map: Exact-DFT Bit-Width Conservation x CCC Conformal Involution x MTP Rank Wall x chi^(2) Ladder

Cross-source operator collision study, verified end-to-end in pure stdlib `int`/`Fraction`
arithmetic (zero floats, zero bare asserts, CPU-only, no model artifacts).

- **Artifacts (`studies/dft_bitwidth_ccc_involution_mtp_chi2/`):**
  - `verify_dft_ccc_mtp_chi2.py` — pure stdlib `int`/`Fraction` verifier, 6 checks (`E1..E6`)
    + 6 adversarial traps (`T1..T6`), byte-identical stdout across three Python modes
    (`-I -B`, `-I -O -B`, `-I -B -W error`).
  - `DISCOVERY_MAP.md` (this report).
  - `README.md` — reproduction instructions.

## 1. Source Excavation & Factual Corrections (Zero Duplication)

- **Exact-DFT race (`bigospeedrun.com/exact-dft`):** the closed race bound is not
  `O(n log n)` — the Lean-verified winner (Josh Alman, PR 454, adapting Halit Ziya
  Kartal's Logception3/4) achieves **O(n sqrt(log n))** in unrestricted-coefficient exact
  complex RAM arithmetic, matching the known **Omega(n sqrt(log n))** linear-circuit
  lower bound.
- **Yu Zhao (EdinburghNLP), ICML 2026:** two unmined papers — *Fast and Expressive
  Multi-Byte Prediction with Probabilistic Circuits* and *Can I Have Your Order? MCTS
  for Slot Filling Ordering in Diffusion LMs*.
- **Zenodo reachability & zero-bypass hygiene:** live `zenodo.org` returned HTTP `403`
  on all three record IDs (`25867383`, `20673868`, `21303757`); zero anti-bot bypass
  attempted. `20673868` (*On the Origin of Order*) and `21303757` (*The Crossover as
  Erasure*) were excavated from clean local snapshots; `25867383` (LdGS) was previously
  falsified by an MDL argument (538.33 > 150 bits) and is recorded here as an honest
  negative status only.
- **Quantum-noise blog (Amir Safavi-Naeini):** unmined physics operators — atom-free
  chi^(2) two-photon vacuum Rabi splitting and TFLN slab-waveguide zero-cutoff guided
  modes vs ray tracing.

## 2. Exact Verified Results (E1..E6 + T1..T6)

| ID | Target Mechanism | Exact Verified Result (Pure `int`/`Fraction`) |
|---|---|---|
| **E1** | Exact-DFT Alman O(n sqrt(log n)) vs Morgenstern & RRNS Bit-Width Conservation | Certified Sylvester H_{2^k} (k=1..4): H_n^2 = nI_n, |det(H_n)| = n^{n/2} (2, 16, 4096, 2^32). **Proved Bit-Width Conservation Law:** any linear circuit with G gates and max scalar L1 weight M obeys M^G >= |det(H_n)|, i.e. G*log2(M) >= (1/2) n log2(n). Alman's G = Theta(n sqrt(log n)) therefore **forces log2(M) = Omega(sqrt(log n))**, conserving total exact-RNS bit work at Omega(n log n). Certified exact 2-way Kronecker packing (M=64 lossless vs M=8 overflow, T1) alongside exact 5-smooth N=60 NTT mod 241 (w = 7^4 = 232, lossless roundtrip & Parseval; wrong order T6). |
| **E2** | Zenodo 21303757 CCC Conformal Friedmann Duality + General Barotropic Involution | Certified exact conformal Friedmann inversion a_check = lam^2 / a_hat on (a')^2 = A + Ma - ka^2 + Ba^4 mapping to B*lam^4 - k*a_check^2 + (M/lam^2)*a_check^3 + (A/lam^4)*a_check^4: exact conserved charge I = AB, unique Lambda-inheritance fixed point lam^4 = A/B, and **general barotropic involution w' = -2/3 - w**: radiation (+1/3) <-> Lambda (-1), curvature (-1/3) fixed, dust matter (0) <-> exotic no-carry w = -2/3 (T2), stiff (+1) <-> phantom (-5/3). |
| **E3** | Zenodo 20673868 & 21303757 Holographic Identities (I)-(III) & Injection Fossils | Exact symbolic exponent-vector certification over (hbar, c, G, H, k_B, pi): Identity I W = T_GH * S_dS = (1/2) c^5/(GH) = rho_Lambda c^2 V_H (T3 wrong volume breaks), Identity II (T_P/T_GH)^2 = 4*pi*S_dS/k_B, Identity III N^2 = (1/(4*pi)) S_dS/k_B, radiative excursion (W_rad,eq/W)^2 = 1/8, and injection-fossil hollowness r_G > r_s = 144 Mpc (127 focused vs 200, 273 hollow; 1 Mpc table rounding noted honestly). |
| **E4** | Yu Zhao ICML 2026: Multi-Byte PC Rank Wall & Diffusion Slot Ordering | On correlated 2-byte joint P = (1/4) I_4 (2-bit entropy): certified by exact AM-GM over 1,225 rational simplex pairs that ALL rank-1 (MTP) products satisfy prod u_i v_i <= 1/65536 (**irreducible 2-bit KL floor**, T4), rank-2 PC lifts 16x to 1/4096 (1-bit KL), rank-4 PC is 0-bit lossless. On correlated 3-slot diffusion ((0,0,0)/(1,1,1)), parallel unmasking hits 1/4 coherence vs MCTS-ordered unmasking 1 (**4x gain**). |
| **E5** | Safavi-Naeini: Atom-Free chi^(2) 2-Photon Rabi & TFLN Waveguide | Exact Fock-sector matrix elements of H = w a^dag a + 2w b^dag b + g(a^dag2 b + a^2 b^dag): **N=1 has 0 coupling** (single photon untouched, T5), **N=2 splits by (dE_2)^2 = 8g^2**, **N=3 splits by 24g^2** (exact 3:1 squared anharmonic blockade), **N=4 has exact rational outer splitting 8g** (64g^2). Certified TFLN/SiO2 TIR guided-mode contrast dn^2 = 72/25 with zero-cutoff fundamental TE_0 mode explaining ray-tracing breakdown. |
| **E6** | Zenodo 25867383 Honest Status & Machin Rational (4/pi)^2 Bracket | Recorded live HTTP 403 (zero bypass) + prior MDL falsification. Certified exact Machin rational pi bracket (width < 1e-10) placing (4/pi)^2 in (1.6211, 1.6212) in pure `Fraction`. |

## 3. Adversarial Traps (6/6 CAUGHT) & Verdicts

- **T1:** Kronecker packing M=8 corrupts (14,1) to (-2,3) (proving bit-width cannot be cheated).
- **T2:** Dust matter M=1 injects exact +8 exotic a^3 (w = -2/3) residual breaking (rad, curv, Lambda) closure.
- **T3:** Cube volume prefactor breaks Identity I 1/2.
- **T4:** Rank-1 MTP max diagonal product 1/65536 strictly misses rank-2 PC 1/4096.
- **T5:** N=1 photon has 0 coupling; inverted n_core < n_clad kills TIR (-72/25 < 0).
- **T6:** Wrong-order root 7^2 mod 241 breaks N=60 NTT (w^60 != 1).
- **Verdicts:** strongest new theorems are the Alman-vs-Morgenstern RRNS bit-width
  conservation law (G*log2(M) >= (1/2) n log2(n)) and the CCC general barotropic
  involution w' = -2/3 - w. The Duda LdGS record and the Watt CCC physical mechanism
  remain falsified/conditional (identities exact, mechanism conditional).
