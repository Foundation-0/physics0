# Exact checks in mathematical physics

This study verifies claims about polarizable-vacuum light bending, extra-dimensional size potentials, quantum measurements, and heat and work balances. It gives the derivations and a replay for readers who want to check the arithmetic.

The primary verifier, `verify_pv_kk_audit.py`, derives the certificates with rational series and exact algebra. The independent oracle, `independent_oracle.py`, recomputes them with different derivations and independent code.

Both engines trust the same interpreter, `Fraction`, and `json` modules. The oracle imports no code from the primary verifier. The two engines represent the same public dimension-six seed vector in different bases.

The cubic potential has a positive local minimum exactly when $b^2/4<ac<b^2/3$ for $a,b,c>0$. The barrier $(5\sqrt5-11)b^2/(32c)$ belongs to the quartic potential at the midpoint in $L^{-4}$. [The manuscript](MANUSCRIPT.md) derives both results and states the assumptions behind the heat bounds.

## Replay

Run from the bundle directory with Python 3.10 or later, which `Fraction` and integer `bit_count` require. Set `INTERPRETER` to its executable. The replay needs a writable temporary directory outside the bundle; the examples use `/dev/shm`, which is Linux-specific, and any writable directory outside the bundle works on POSIX systems.

```sh
export PYTHONDONTWRITEBYTECODE=1
export TMPDIR=/dev/shm
"$INTERPRETER" -I -B verify_bundle.py --root . --check
"$INTERPRETER" -I -O -B verify_bundle.py --root . --check
"$INTERPRETER" -I -B -W error verify_bundle.py --root . --check
```

For a deliberate reseal, run the same verifier with `--seal` in place of `--check`. It runs the study and writes the receipt and manifest. Each check runs both engines and the fault suite, and compares their ordinary and optimised executions. Temporary copies allow read-only replay.

| File | Purpose |
|---|---|
| `README.md`, `MANUSCRIPT.md` | Replay instructions and proofs |
| `verify_pv_kk_audit.py`, `independent_oracle.py` | Exact engines |
| `mutate_pv_kk_audit.py` | Paired mathematical faults, certificate edits, and crash accounting |
| `verify_bundle.py` | Path and source checks, replay, and resealing |
| `CERTIFICATES.json` | Canonical integers and reduced rational pairs `[numerator,denominator]` |
| `BUNDLE_RECEIPT.json` | Measured replay counts and elapsed nanoseconds at sealing |
| `SHA256SUMS.txt` | Digests of the other eight files |

The deflection arrays start at order one and omit the factor of $\pi$ at even orders. `photon_radius_impact` stores the common prefactor and the two exponents of $e$. The last two quartic midpoint entries are the rational and $\sqrt5$ coefficients in units of $b^2/c$.

Exit codes 10 and 11 report a mathematical or certificate rejection. Exit codes 12 and 13 report a guard rejection or timeout. Unexpected crashes fail the replay and receive zero rejection credit.

A live control spawns a child whose SIGTERM-ignoring grandchild sleeps, requires exit 13 from the nested suite, and confirms both descendant PIDs are dead afterward. The manifest checks file consistency. Authentication requires an independently trusted digest or signature.
