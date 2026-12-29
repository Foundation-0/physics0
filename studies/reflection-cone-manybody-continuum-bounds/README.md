# Reflection-cone many-body continuum bounds

Exact lower bounds on the ground-state energy of several quantum spin and Hubbard models, an
eighth-order entropy (Pinsker) budget, and a charged-area bound that holds for several gauge fields at
once. Every number is backed by an integer certificate that a short verifier re-checks with no floating
point, plus a Lean 4.37.1 file that proves the key inequalities from `import Init` alone.

## What is here

`ManyBodyContinuumBounds.lean`: 31 theorems, `import Init` only, no `sorry`, `admit`, `axiom`,
`native_decide`, or `unsafe`. Proves the LDL^T tile bound, the positive-cone (Collatz-Wielandt) bound,
the transfer inequality Tr K^k <= (Tr K)^k, the isotropic-maximum lemma, the eighth-order sum-of-squares
entropy split, and the multi-field charged-area bound with its obstructions.

`verify_exact.py`: the exact checker. Standard library only, `int` and `Fraction` arithmetic, no floats.
Reads only the integer certificates and re-checks every claim.

`run_r4.py`: runs the checker in three Python modes (`-I -B`, `-I -O -B`, `-I -B -W error`) and confirms
byte-identical output.

`R4.txt`: the recorded three-mode output (byte parity 3/3).

`cert_*.json`: the integer certificates (square, J1-J2, Hubbard, and a 4x4 calibration certificate used
for mutation tests).

`lean_receipt.txt`: the guarded `lake build` and `leanchecker --fresh` receipt.

`SHA256SUMS`: checksums for every file.

`REPORT.md`: the full study write-up.

## Headline results (energy per site, exact rational lower bounds)

| Model | Prior bound | New exact bound |
|---|---:|---:|
| J1-J2 at J2/J1 = 1/2 | -0.53273969 | -10451/20000 = -0.52255 |
| Hubbard U = 8, half filling | -0.76892250 | -517073/800000 = -0.64634125 |
| Square Heisenberg | -0.68968807476 | -4307/6250 = -0.68912 |

These improve on the prior exact bounds but do not beat the best published numerical values. They are
tagged N0 (no priority claimed), and the method's novelty is undetermined.

## Reproduce

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -I -B run_r4.py
lake build
lake env leanchecker --fresh ManyBodyContinuumBounds
```

## Status and gaps

The exact-arithmetic certificate chain (integer Cholesky with strictly positive pivots, residual row
sums, mirror symmetry, gauge equivalence) is fully machine-checked and reproduced byte-for-byte.

The continuum inequalities (eighth-order entropy SOS, multi-field charged area, three obstructions) are
exact and partly formalized in Lean.

Not machine-checked: the Step-1 reflection-positivity transfer from a finite torus to the bulk, and its
fermionic version. All three headline energy rows depend on this written argument. The fermionic sign
computation is supported only by floating-point evidence. Treat the energy rows as conditional on that
step until it is formalised.

Hubbard at filling n = 7/8 is not improved by this method (the pi-flux boundary condition costs more
than the cone bound gains there).

No 6x6 torus bound is certified. That is the clear next step.

See `REPORT.md` for the full argument, the mutation-testing methodology, and the literature comparison.
