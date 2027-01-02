# Cosmic censorship, a Collatz descent record, polar variance polarization, and orthogonal write protection

This bundle certifies six exact-arithmetic operator results in pure standard-library
`int`/`Fraction` arithmetic, each with adversarial negative controls:

| Result | Statement |
|---|---|
| Cosmic censorship Tier I, zero-float | Pure-`Fraction` CODATA 2022 squared-scale arithmetic certifies $\Phi_{\mathrm{vac}} = \hbar G/c^2$, the exact gravitational coupling $\alpha_G = m_e^2/m_P^2 \in (175, 176)\times 10^{-47}$, pair-creation ratio $8\pi\alpha_G \in (440, 441)\times 10^{-46}$, stability-ball shattering $> 28\times 10^{14}$, and graviton occupation below `1` at solar scale for all $\kappa \le 10^{40}$, with the exact Hubble `l=1` classicality threshold `kappa_crit = 23`. |
| Collatz descent record | The exact accelerated orbit of `n = 898696369947` first descends below its start at odd step `m = 347` with exact valuation sum `S = 551` (mean `551/347`), reaching `1` in `424` odd steps; `n = 63728127` has raw stopping time `949`; all `306` valuation vectors for `m = 1..5` admit only the trivial `x_0 = 1` cycle under the proved bound `S <= 2m`. |
| Arikan polar variance law | The recursion $Z^- = 2Z - Z^2$, $Z^+ = Z^2$ conserves the martingale mean exactly at every depth `d = 1..6` and obeys the exact Variance Polarization Law $\operatorname{Var}(d) - \operatorname{Var}(d-1) = \mathbb{E}[Z^2(1-Z)^2] > 0$, unlike uniform RRNS error distance `d_min = 3`. |
| Orthogonal spectral writes | An exact rational Hadamard-block frame $R \in O(8,\mathbb{Q})$ with double-sided null-space shield and growing key-lock gives `0` protected-band drift and `0` prior-key leakage across `3` sequential batches, with a hard saturation cap of exactly `408` zero-interference batches on a 30B-class reference dimension. |
| Latent concept centering | The idempotent centering projector $H_V = I_V - \frac{1}{V}\mathbf{1}\mathbf{1}^\top$ kills the arbitrary softmax normalizer gauge with exact `0` error on $\mathring{W}^\top C = \mathring{P}^\top L$, and exact parallelogram analogies (`king-man+woman-queen`) hold in the embedded space. |
| Pythagorean orthogonal invariance | An exact rational rotation $R \in O(6,\mathbb{Q})$ built from `(3/5,4/5)`, `(5/13,12/13)`, `(8/17,15/17)` blocks leaves Word Gram, Context Gram, and softmax dual-Gram logits exactly invariant; a non-orthogonal shear breaks them. |

The [discovery map](DISCOVERY_MAP.md) records sources, scope boundaries, all six
pillars (P1-P6) and all six adversarial traps (T1-T6).

## Reproduce the checks

Use Python 3.10 or later on Linux. The program uses only the standard library.

~~~sh
export PYTHONDONTWRITEBYTECODE=1
python3 -I -B verify_cosmic_polar_collatz_orthogonal.py
python3 -I -O -B verify_cosmic_polar_collatz_orthogonal.py
python3 -I -B -W error verify_cosmic_polar_collatz_orthogonal.py
~~~

All three modes must print byte-identical stdout (compare with `sha256sum`) and report
`6/6` pillars and `6/6` traps passed, exiting `0`. The verifier uses zero floats and zero
bare `assert` statements; every check returns an explicit boolean.

| File | Contents |
|---|---|
| `verify_cosmic_polar_collatz_orthogonal.py` | Exact CODATA 2022 Fraction arithmetic for cosmic censorship Tier I with the Hubble `l=1` `kappa_crit = 23` threshold, the Collatz record orbit and exhaustive `m = 1..5` cycle-vector check, the Arikan polar martingale and variance polarization law, the `O(8,Q)` Hadamard-block null-space shield with key-lock and the `408`-batch saturation cap, the latent-concept centering gauge identity, the Pythagorean `O(6,Q)` dual-Gram invariance, and traps T1-T6. |
| `DISCOVERY_MAP.md` | Sources, scope boundaries, per-pillar results, traps, and verdicts. |
| `README.md` | This file. |
