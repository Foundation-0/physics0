# RGBV quadratic-metric unification, metallic-mean crossings, and horizon-inertia tomography

This study verifies, with exact rational arithmetic (pure Python stdlib, zero floats), the RGBV bilinear map on C^2 and its unification of Pauli / Stokes / Jones / Mueller / Bloch / Hopf / Berry / density-matrix calculus; proves the Metallic-Mean Crossing Theorem on all table rows and generalizes it to the full 4D complex Hopf lift and higher-degree crossings; pinpoints the exact SU(3) Gell-Mann cubic Casimir obstruction that separates SU(2) from SU(3); and confronts four horizon-inertia models (MiHsC linear, Hamiltonian `(1+alpha)^(-2)`, Milgrom `(1+alpha)^(-1)` / `(1+2alpha)^(-1)`, and the Balian-Bloch Unruh cavity response of Foundation-0/physics0#63) against exact rotation-curve and baryonic Tully-Fisher asymptotics.

The full mathematical report with every theorem, table, and exact witness is in [REPORT.md](REPORT.md).

## Headline results

- **RGBV null cone** `R^2+V^2+B^2 = G^2` verified on exact Q(i) probes and symbolically in `Q[xr,xi,yr,yi]`; exact SU(2)→SO(3) and SL(2,C)→SO+(1,3) homomorphisms; Jones↔Mueller↔RGBV consistency; exact Berry curvature `= 2/D^2 = ½ × solid-angle form`, QFI metric `4/D^2`, and Bargmann triangle invariant with `tan(Ω/2) = 3/19`.
- **Metallic-Mean Crossing Theorem**: `|RG| = s` with `|B| = s` gives `G^4 − s^2 G^2 − s^2 = 0`, `G^2 = s·δ_s`, `r = (s·δ_s)^{1/4}`, `|sin 2θ| = δ_s^{-1}` — all four rows (s = 1/√2, 1, 2, 3) verified exactly in Q(√2), Q(√5), Q(√13). The Lamé-squircle value at the crossings is **not** `s` (trap T2).
- **4D Hopf lift**: crossings A/B share the quartic `G^2 = s·δ_s` with complementary golden latitudes `sin^2θ_A = cos^2θ_B = 1/δ^2`; at s = 1, `cos^2θ = 1/φ` and `Ω/(2π) = 1 − φ^{-1/2}`. The mission formula `1 − δ_s^{-1/2}` is exact **iff s = 1** (trap T4).
- **Higher-degree crossings** `|G^k R| = s`: `G^{2k+2} − s^2 G^{2k} − s^2 = 0`; k=2 gives the supergolden/Narayana cubic `w^3 − w^2 − 1` with discriminant **−31** and Galois group **S₃**; k=3 gives `w^4 − w^3 − 1` with discriminant **−283** and Galois group **S₄** (disc(quartic) = disc(resolvent cubic) exactly).
- **SU(3) obstruction**: for SU(2), `det ρ = (G^2−R^2−V^2−B^2)/4` is quadratic in the bilinears (the null cone); for SU(3), `det ρ` is genuinely cubic (Newton identity) and is **not determined by the quadratic bilinears** — exact witness pair with equal `G` and equal `tr ρ^2` but `det` 0 vs 1/54. Rank-1 SU(3) probes give `Σ n_a^2 = (4/3) G^2 ≠ G^2` (trap T5); the missing invariant is the symmetric `d_abc` cubic Casimir.
- **Physics tomography**: MiHsC `1−2α` goes negative for `α > 1/2` (trap T1); the Hamiltonian `(1+α)^{-2}` matches MiHsC to first order (slope −2, exact Taylor identity) but implies a **rising** rotation curve `v^6 = GM a_0^2 r` (`v ~ r^{1/6}`) and BTFR slope **6** instead of the observed flat `v^4 ∝ M` slope 4 (trap T3); Milgrom `(1+α)^{-1}` gives flat `v^4 = GM a_0` and `(1+2α)^{-1}` gives flat `v^4 = 2GM a_0` with slope −2 at `α=0`. The `(1+cα^p)^{-q}` family is flat **iff p·q = 1**, and then the BTFR slope is exactly 4. Law-2b steelman: reinterpreting `α` as the square-root ratio `√(a_0/a)` rescues the Hamiltonian form exactly — `v^4 = GM a_0 (1 + (1+2β)/β^2)`. Balian-Bloch (physics0#63) matches first order `−2α` but its second-order coefficient `π^2/9` is provably distinct from the Hamiltonian's 3 (Archimedes bounds), its dual-BC linear term cancels exactly, and its deep-MOND tail is exponential; exact Cassini kill factors (probes `α_C = 10^{-4}`, `ε = 10^{-5}`): MiHsC 20 and Hamiltonian ≈ 20 (excluded), Balian-Bloch dual-BC < 33/700 (survives).
- **Convergence**: Hurwitz-Hopf norm multiplicativity holds exactly in dimensions {1,2,4,8} and fails at 16 (physics0#58); EightCurrent S³ tight frame `T T† = 4 I₂` over Q(i), ThermalGauge `(p,q)` law `tr A^3 = N p q (q−p)` with charge fixed iff `q−p = 1` and SU(5) hypercharge `tr^2 = tr^3 = 30`, CAR16 dimension `2^16 = 65536` with exact Jordan-Wigner relations (diffusion#17); Moreno 16D sedenion projector with exact ranks 4+8+4 (math0#718).

## Replay the verification

Requires only Python 3.10+ (standard library; no numpy/sympy). From this directory:

```sh
python3 -I -B verify_rgbv_metallic_mihsc.py
python3 -I -O -B verify_rgbv_metallic_mihsc.py
python3 -I -B -W error verify_rgbv_metallic_mihsc.py
```

All three modes exit 0, write nothing to stderr, and produce byte-identical stdout:

- `PASS=13, FAIL=0, TRAPS=6/6`, zero bare `assert` statements, zero float literals (AST self-scan reported in the payload)
- stdout SHA-256: `07794a8bb3a903d21558183eaf71bed7c0fb3502f6d99dafe0d4852d426447ca`
- script SHA-256: `8ce93f76db19391d8e79fc2d7949a693aeee4d369730ccb6e04f03f43af405c0`

## Files

| File | Contents |
|---|---|
| `REPORT.md` | Standalone mathematical report: every verified theorem, table, exact witness, and the trap ledger |
| `verify_rgbv_metallic_mihsc.py` | Executable exact oracle: Q(i)/Q(√D)/polynomial/Fraction-matrix arithmetic, 13 checks, 6 adversarial traps, AST self-scan, deterministic JSON payload |

WEIGHTS=0 — no binary weights, no network, no GPU; local exact arithmetic only.
