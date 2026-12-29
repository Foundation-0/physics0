# How low can the ground-state energy of a frustrated magnet go?

This study certifies exact lower and upper bounds on the ground-state energy per site of five quantum many-body models in the thermodynamic limit (the infinite lattice): the square-lattice Heisenberg antiferromagnet, the $J_1$-$J_2$ model at six couplings including the frustrated point $J_2/J_1=1/2$, the kagome and triangular Heisenberg models, and the square-lattice Hubbard model at five interaction strengths and two fillings.

All 19 brackets have exact rational endpoints. Every bound carries a certificate that the included verifier re-checks in exact integer arithmetic. No floating-point number enters any proof.

## Results

| Model | Lower bound | Upper bound | Width |
|---|---|---|---|
| Square Heisenberg | $-0.68968807476$ | $-0.624399842993$ | $0.0653$ |
| Square $J_1$-$J_2$, $J_2/J_1=1/2$ | $-0.53273969$ | $-0.469097309363$ | $0.0636$ |
| Kagome | $-0.46647072$ | $-0.41772246119$ | $0.0487$ |
| Triangular | $-0.59564451$ | $-0.481852706824$ | $0.1138$ |
| Hubbard $U=8$, $n=1$ | $-0.7689225$ | $-0.378240350597$ | $0.3907$ |
| Hubbard $U=8$, $n=7/8$ | $-1.0724884625$ | $-0.550794529233$ | $0.5217$ |

All 19 brackets with exact numerators and denominators are in [brackets.tsv](brackets.tsv). Full derivations, certificate design and literature comparisons are in [REPORT.md](REPORT.md).

## How the bounds are proved

Each lower bound writes the Hamiltonian minus the bound as a sum of translated local pieces, each provably positive semidefinite. The verifier checks every piece by exact integer factorization with strictly positive pivots, and checks that the translated pieces reassemble into the Hamiltonian exactly.

Because the pieces are local and positive, the bound holds for every state on every sufficiently large torus, including states that break symmetry. Upper bounds come from explicit finite trial states whose energies are exact ratios of integer quadratic forms, plus an exact free-band construction at zero interaction. The thermodynamic limit follows from a boundary estimate, not from extrapolating finite-size data.

## Verify

Run from this directory with Python 3 and, for the formal soundness file, Lean 4.37.1:

```sh
sha256sum -c SHA256SUMS
python3 -I -B verify_manybody_sdp_exact.py
python3 -I -B run_r4_all.py
python3 -I -B run_flux.py
cd lean && lake build
```

`run_r4_all.py` reruns the full verifier in three isolated interpreter modes and requires byte-identical output. The verifier also rejects 613 deliberately corrupted certificates as negative controls. `SHA256SUMS` covers every committed file except itself and `checksum_check.txt`, which records the outcome of the check.

## Status

- **Proved.** All 19 brackets with exact rational endpoints, machine-checked as described above. [lean/ManyBodyRdmCert.lean](lean/ManyBodyRdmCert.lean) proves the general soundness of the certificate calculus and imports only `Init`.
- **Computed.** The certificates were found by numerical search. The search output has no authority; the verifier re-derives every check from the stored data alone.
- **Evidence only.** The literature comparisons in the report. No literature value enters any proof.
- **Known limit.** The strongest square-lattice lower bound ($-0.68968807476$) transfers a finite periodic result to the infinite lattice by a reflection argument that is proved in the report prose but not yet machine-checked. The fully machine-checked local bound for the same model is $-0.69509908245$.
- **Ceilings.** Exact ceiling calculations in the report show which models cannot be improved by retuning the current certificates.
