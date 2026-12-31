# Exact equilibrium, finite reconstruction, and observer inversion

This study proves exact rational theorems about finite permutation dynamics under coarse observation and about rational linear observer-medium inversion. All computations use integer and fraction arithmetic. No floats appear anywhere.

| Question | Answer | Status |
|---|---|---|
| Can a reversible finite system show prediction ambiguity at exact equilibrium? | Yes. The collision defect is positive while the coarse distribution is stationary. | Proved |
| Does stationarity imply detailed balance? | No. A four-state torus counterexample is minimal. | Refuted |
| How many observations restore deterministic prediction? | At most N - m + 1 for N states and m symbols. | Proved |
| When is microstate reconstruction possible? | Exactly when no nontrivial observation-preserving centralizer symmetry exists. | Proved |
| What are the sharp reconstruction thresholds? | ceil(log_m N) <= k* <= N - m + 1. Both bounds are attainable. | Proved |
| Can a local observer recover a multidimensional state? | Yes, when the observability matrix has full column rank by depth d. | Proved |
| What is the exact white-noise amplification? | Tr((A_k^T A_k)^{-1}). | Proved |
| Do spectral gap, window, and alphabet size determine reconstruction error? | No. Three isospectral channels give different risks. | Refuted |

## Replay

Run these commands from the bundle directory. The scripts use only the Python standard library with exact integer and fraction arithmetic.

```sh
python3 -I -B verify_bundle.py --root . --check
python3 -I -O -B verify_bundle.py --root . --check
python3 -I -B -W error verify_bundle.py --root . --check
```

A full check verifies all eight hashes, replays the exhaustive census over all permutations and partitions through N = 5, runs the independent oracle in both interpreter modes, and exercises the mutation suite. The check reads a sealed directory without write access.

```sh
python3 -I -B verify_bundle.py --root . --seal
```

Sealing regenerates the certificates from six source files and compares standard and optimised replays before installing the seal. [Seal receipt](BUNDLE_RECEIPT.json)

## Verification scope

- [Primary verifier](verify_equilibrium_observer.py) runs the exhaustive census, both sharp construction families, all torus and shift witnesses, the observer inversion formulas, and the isospectral channel risks.

- [Independent oracle](independent_oracle.py) recomputes every certificate value from first principles. It uses different algorithms and data structures, such as direct word enumeration instead of history generators and Gram-Schmidt column factorization instead of row reduction. It shares no code with the primary verifier.

- [Mutation suite](mutate_equilibrium_observer.py) pairs each semantic edit with its unmodified baseline under standard and optimised execution. A negative control confirms the scorer distinguishes mathematical rejections from crashes.

- [Certificates](CERTIFICATES.json) record census counts, explicit witness values, amplification laws, and reconstruction risks as exact rationals.

[Manuscript](MANUSCRIPT.md) contains complete proofs and scope accounting.
