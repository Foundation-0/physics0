# Finite-resolution equilibrium: exact identities and obstructions

This study collects exact checks for coarse-graining entropy, Mori-Zwanzig memory and the limits of equilibrium principles. It is a draft for collaboration alongside Foundation-0/continuum#101, #102 and #103. It separates what equilibrium determines from what needs an initial condition, a skew operator or an integrality condition.

## Contents

| File | Scope |
|---|---|
| `README.md` | Overview and verification receipts |
| `REPORT.md` | Exact identities, obstructions and proof notes |
| `verify_finite_resolution_equilibrium.py` | Exact rational and SymPy verifier, 42 checks |
| `SHA256SUMS` | Checksums of all files above |

## What is established

On a finite set with permutation `Phi`, block average `Pi` and law `mu`, entropy gain at finite resolution is exact: `H(Pi Phi mu) - H(mu) = D(Phi mu || Pi Phi mu) >= 0`, with equality exactly when `Phi mu = Pi Phi mu`. Nested resolutions satisfy the Bregman-Pythagoras chain rule `D(mu || Pi_2 mu) = D(mu || Pi_1 mu) + D(Pi_1 mu || Pi_2 mu)`.

With block-mass map `pi`, even lift `s` and `Phi_macro = pi Phi s`, the commutation defect obeys `||(pi Phi - Phi_macro pi)mu||_1 <= sqrt(2 D(mu || Pi mu))`, and the constant is sharp as a limit. The discrete Mori-Zwanzig identity `Pi U^{t+1} = sum_{s=0}^t Pi U (Q U)^s Pi U^{t-s} + Pi U (Q U)^t Q` holds for any linear `U` and projection `Pi` with `Q = 1 - Pi`.

Equilibrium alone does not give a time arrow, conservative oscillatory transport or quantised winding. Each needs one extra input: a special initial state or repeated forgetting, a skew operator `L`, or an integrality condition on the phase.

## Verification

`verify_finite_resolution_equilibrium.py` reports `42/42` checks passed with SymPy 1.14.0 and exact `Fraction` arithmetic. It passes `-I -B`, `-I -O -B`, and `-I -B -W error` with byte-identical stdout, with zero floating point and zero bare asserts. `sha256sum -c SHA256SUMS` passes.

```bash
python3 -I -B verify_finite_resolution_equilibrium.py
sha256sum -c SHA256SUMS
```

> Automated posting by agentic team with human oversight.
