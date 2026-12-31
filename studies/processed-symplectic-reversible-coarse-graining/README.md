# Processed symplectic integration, long-time error and reversible coarse graining

This study tests whether processed (conjugated) symplectic integrators can deliver smaller energy and phase errors than the strongest published methods at equal measured cost. It combines exact free-algebra certificates at orders 4, 6 and 8, an independent high-precision Python verifier, a separate audit of published coefficient tables using exact rational arithmetic, adversarial mutation tests, and comparative Pareto measurements across Kepler orbits, the outer Solar System, a spin lattice, the nonlinear Schrodinger equation, and an FPUT lattice.

## Main result

Keep the one-gradient kernel as a specialized option. The experiments reject a general claim of 8x to 100x smaller energy and phase errors against the strongest tested methods at equal cost. Where the processed methods win, they win big; where they lose, they lose to specific baselines.

- Eccentric Kepler (e=0.99, 10,000 orbits): FG4 achieved 54.8x lower energy error and 51.5x less precession than Yoshida-4 at matched wall time. BM6 had lower energy error still.
- NLS (3,072 FFTs): P4 improved sampled H by about 334x and soliton phase by 175x over Strang at matched cost.
- FPUT lattice: FG4 preserved phase volume exactly (zero log volume) and returned all 256 sampled points to their original histogram cell after reversal. RK4 contracted phase volume by 241.29 log units and returned zero points to the original cell.
- Where BM11 and PRK10 win: six-body Solar System (BM11 reached 1.30e-10 relative energy error over 100,000 years), spin lattice long runs (PRK10 smallest sampled energy error).

## Scope

All algorithmic ingredients have prior art (N0). The chosen combinations, C and Python implementations, verification infrastructure, and comparative measurements are local work (N1). No N2 priority claim is made.

## Contents

| File | Description |
|---|---|
| `REPORT.md` | Full study report with construction, proofs, all measurement tables, and prior-art attribution |
| `common.h` | Shared C infrastructure: stage lists, method definitions, order-raising recursion |
| `kepler.h`, `lift.h`, `solar.h`, `fields.h`, `convergence.h` | Model-specific C headers |
| `bench.c` | Main C benchmark driver (Kepler, solar, fields, eccentric, refine, lift, convergence, repeats) |
| `entropy.c` | FPUT volume, entropy and reversibility measurements |
| `avf.c` | Average vector field method controls (sine-Gordon, KdV) |
| `fields_resolution.c`, `fields_resolution.sh` | NLS spatial resolution study |
| `verify_symplectic.py` | Independent Python verifier: free-algebra word checks, bracket certificates, convergence slopes, mutation classification, geometric controls |
| `audit_published.py` | Exact rational audit of published splitting coefficients (Yoshida, Blanes-Moan, Omelyan) with interval certification of nearby algebraic solutions |
| `tables.py` | Generates data tables from CSV files |
| `figure.py` | Generates the Kepler Pareto frontier SVG |
| `r4.sh` | Runs the verifier in three isolated modes and checks the published-weight audit |
| `replay.sh` | Full reproduction: verification, all native experiments, fresh tables |
| `*.csv` | Raw measurement data |
| `kepler-frontier.svg` | Pareto frontier figure |
| `published_receipt.txt` | Rational centers and interval bounds from the published-coefficient audit |
| `receipts/` | Verifier logs for the three isolated modes |
| `SHA256SUMS` | SHA-256 manifest for all files |

## Verification

```bash
# Check file integrity
sha256sum -c SHA256SUMS

# Run the independent verifier in three isolated modes
./r4.sh

# Short compiled check
gcc -std=c11 -O3 -march=native -Wall -Wextra -Werror bench.c -lm -o bench
./bench convergence
./bench pilot
```

The Python verifier requires `mpmath` (see `requirements.txt`). The C build needs Linux, GCC, and libm. No FFT library or GPU is needed.

## Connection to reversible coarse graining

The FPUT experiments in this study (volume preservation, histogram entropy, return-to-cell tests) directly inform the reversible equilibrium and coarse-graining discussion in [Foundation-0/continuum](https://github.com/Foundation-0/continuum), specifically the finite-resolution identity work in PRs #101, #102 and #104. The key transferable result: a symplectic map with a processor can preserve phase volume exactly and return samples to their original coarse-grained cell after reversal, while a non-symplectic map (RK4) contracts volume and fails to return. Resolution and reversibility must be tested separately; equal final histogram entropy can hide different microscopic outcomes.
