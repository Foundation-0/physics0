# Exact bounds for quantum magnets

This bundle proves and checks three energy bounds for spin-$1/2$ magnets. It includes the trial states, local operators, previous endpoints and exact arithmetic needed to reproduce the results.

| Model | Result |
|---|---|
| Shastry-Sutherland | The dimer product loses to a fixed 16-spin tile above $11223529618243007/15706160136742410$. This is the first crossing among the supplied decreasing trial lines. |
| Simple cubic and face-centred cubic | Optimising the spin amplitudes within three periodic dimer orders lowers ten previous upper bounds. An eleventh entry already attains the optimum. |
| Pure Kitaev point of the honeycomb Kitaev-Heisenberg model | Conditional on the vortex-free energy formula, both signs lie in $[-196824654693986708,-196824654693986707]/10^{18}$. |

The [manuscript](MANUSCRIPT.md) gives the Hamiltonians, proofs and exact endpoint tables.

## Reproduce the checks

Use Python 3.10 or later on Linux. The programs use the standard library.

~~~sh
export PYTHONDONTWRITEBYTECODE=1
python3 -I -B verify_bundle.py --check
sha256sum -c SHA256SUMS.txt
~~~

The default mode is read-only. It checks every file, runs both mathematical verifiers and the mutation suite in three Python modes, and compares their output byte for byte. Use `--root PATH` to select a copy of the bundle. Use `--write` to recompute the certificate and seal the bundle.

| File | Contents |
|---|---|
| `verify_quantum_magnetism.py` | Swap expectations, an integer Cholesky proof, signed bond counts and a forward moment recurrence. |
| `independent_oracle.py` | Exchange losses, a periodic operator cover, rounded Schur complements, direct torus energies and a reverse moment recurrence. |
| `mutate_quantum_magnetism.py` | Edits each verifier in memory and distinguishes mathematical rejections, certificate refusals and crashes. |
| `verify_bundle.py` | Checks the file inventory, exact arithmetic syntax and output in standard, optimised and warnings-as-errors modes. |
| `CERTIFICATES.json` | Exact inputs and derived claims. Fractions appear as strings or pairs of integers. |
| `BUNDLE_RECEIPT.json`, `SHA256SUMS.txt` | Replay counts and output digests, and the byte-level manifest. |
