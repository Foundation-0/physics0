# Exact PDE enclosures and quantum many-body energy and gap certificates

This study certifies equilibria of dissipative PDEs and lower bounds for quantum spin systems using only integer and rational arithmetic. It covers 16 Fourier equilibria of the Kuramoto-Sivashinsky and Swift-Hohenberg equations, a Kolmogorov flow on the square torus, absorbing sets for the Lorenz-63 and Lorenz-96 systems, 34 energy certificates and 11 gap or obstruction witnesses for spin-1/2 lattices.

Every claim replays from the JSON files in `certificates/` with two independent Python verifiers. The scalar kernel inequalities are also proved in Lean 4.37.1.

## Main result

Two enclosures strictly improve the published bounds they compare against. At viscosity 3/4 the Kuramoto-Sivashinsky error about the same three-mode center falls from the published 0.084 to at most 41/12500. At the printed Day, Lessard and Mischaikow Swift-Hohenberg parameters the new ball fits strictly within 1/5500 of every published interval half-width.

The remaining results are self-contained exact benchmarks with no priority claim, plus local obstructions. Finite Fourier support fails for nonconstant KS and SH solutions. Specific two-edge and star gap tests fail on the patches identified in `REPORT.md`.

## Scope

The two matched enclosure refinements are strict improvements over the specified published enclosures (N1). All other results are self-contained exact benchmark verifications (N0); historical priority and global records are unestablished. Each obstruction is local to the method and size tested. CPU numerical search proposed candidates only; approximate eigenvalues play no role in verification.

## Contents

| File | Description |
|---|---|
| `REPORT.md` | Full study report with constructions, proofs, all tables, and literature comparisons |
| `verify_cap_pde_exact.py` | Independent verifier for the PDE and SOS certificates, with mutation tests |
| `verify_quantum_bounds_exact.py` | Independent verifier for the energy and gap certificates, with mutation tests |
| `run_r4.py` | Offline replay: runs both verifiers under three isolated interpreter profiles and compares receipts |
| `pde_1d.py`, `sh_matched.py`, `kolmogorov.py` | Certificate construction and checks for KS, SH, matched SH and Kolmogorov flow |
| `energy.py`, `gap.py` | Certificate construction and checks for spin-lattice energy and gap bounds |
| `replay.py` | Small common CLI for isolated offline certificate replay |
| `gen_1d.py`, `gen_gap.py`, `gen_ns.py` | Regenerators for the corresponding JSON witnesses |
| `certificates/` | 63 JSON witness files (PDE and quantum) |
| `results/summary.csv` | All 214 reported quantities |
| `R4.txt` | Receipt of the saved three-profile replay |
| `lean/` | Self-contained Lean 4.37.1 project proving the scalar kernel inequalities |
| `SHA256SUMS` | SHA-256 manifest for all files in this study |

## Verification

```bash
export CUDA_VISIBLE_DEVICES=""
python3 -I -B run_r4.py --check
sha256sum -c SHA256SUMS
```

`run_r4.py --check` re-runs both verifiers under `-I -B`, `-I -O -B` and `-I -B -W error`. It requires byte-identical output within each verifier and compares against the saved `R4.txt` and `results/summary.csv`. Omit `--check` to regenerate them.

The saved run rejected 42,062 mutations (2,606 KS/SH/Lorenz, 99 matched SH, 8,049 Navier-Stokes, 29,066 energy and 2,242 gap). An AST audit finds no bare assertions or floating-point literals in the 12 Python files.

The Lean project in `lean/` pins `leanprover/lean4:v4.37.1` and imports only `Init`:

```bash
cd lean
lake build
lake env printenv LEAN_PATH   # then run: leanchecker --fresh RadiiPolynomial
```

`lean/RadiiPolynomial.lean` compiles under Lean 4.37.1 and passes `leanchecker --fresh` with exit code 0. It declares 12 theorems (11 public, 1 private) with zero `sorry`, `admit`, `axiom`, `native_decide` or `unsafe`. Banach's fixed-point theorem, spectral theory and the Python computations remain outside Lean; the geometric counting identities and positivity premises are explicit hypotheses.

Only the Python standard library is needed. No GPU, network access or third-party package is used.
