# Exact Dirac gamma matrices in four dimensions

Three independent implementations check the Dirac–Pauli, Weyl–chiral and
purely imaginary Majorana frames with metric `diag(+1,−1,−1,−1)`. Each acts
on four complex components. The [proofs and conventions](PROOFS.md) explain
the dimension bound, similarities, spin sums and chirality obstructions.

## Run

Use Python 3.10 or later, GNU Make, `sha256sum` and a C11 compiler with
POSIX clocks, address and undefined-behavior sanitizers, and x86 target
attributes for the vector kernels. Python uses only the standard library.

```sh
make check
make bench
```

`make check` sets `OMP_NUM_THREADS=1`, checks the SHA-256 manifest, runs both
Python programs under `-I -B`, `-I -O -B` and `-I -B -W error`, then runs
optimized and sanitized native builds. Every check remains active under
optimization. The build uses `-std=c11 -Wall -Wextra -Werror -Wpedantic`.
Use `make clean` to remove the binaries.

## Coverage per frame

| Certificate | Checks |
| --- | --- |
| Clifford relations | 16 ordered pairs, 4 squares and 4 Dirac adjoints |
| Trace of 1, 2, 3, 4 generators | 4, 16, 64, 256 tuples |
| Trace with γ⁵ | Scalar, 16 pairs and all 256 quartets, including 24 nonzero orientations |
| Clifford basis | Rank 16 and all 256 dual trace pairings |
| Contractions | 1 + 4 + 16 + 64 multilinear coefficients |
| Spin | 36 Lorentz brackets, 24 actions on generators and 6 finite boosts |
| Chirality | Two rank-two projectors, scalar and vector bilinears |
| Momentum | 80 exact four-vectors, including 32 positive-mass shells with both projectors and spin sums |

[verify.py](verify.py) constructs dense matrices from Pauli blocks and
calculates with integer pairs and rational pairs of `Fraction` values.
It checks each coefficient of the polynomial identities, then evaluates
rational examples. [crosscheck.py](crosscheck.py) derives the matrices
independently as products of bit flips, sign changes and powers of i.
It clears rational denominators and reduces products by bit parity. The
programs share no arithmetic or verification code.

## Data

`make data` regenerates the three JSONL files and [SHA256SUMS](SHA256SUMS).
Verification regenerates their canonical bytes in memory and requires an
exact match, including the manifest. All indices and components start at zero.

* [frames.jsonl](data/frames.jsonl) contains three arrays indexed by
  generator, row and column. Each entry is `[real,imaginary]`.
* [traces.jsonl](data/traces.jsonl) lists 256 lexicographic index tuples
  with the common `trace` and `trace5` results as Gaussian integers.
* [momenta.jsonl](data/momenta.jsonl) stores contravariant `p`, its Minkowski
  square `p2` and optional `mass`. Rationals are reduced
  `[numerator,denominator]` pairs with positive denominators.

## Native engine

The [C verifier](native/verify.c) contains its own signed permutation tables
and generates its own inputs. Runtime feature checks select every supported
kernel among scalar, AVX2 and AVX-512F. Unsupported vector paths are skipped.
The [kernels](native/kernels.c) multiply batches of eight complex 4×4 matrices.
Each SIMD lane holds one matrix's component. Integer partial products
implement full 64-bit multiplication within the [proved bounds](PROOFS.md#native-integer-bounds).

Each backend checks 256 dense products against a separate three-multiply
formula. For each frame it checks all Clifford pairs, both four-index trace
tables and 4,096 cases each of slash dispersion, double-slash contraction
and positive-energy idempotence. A trace recovers each input component
independently of the dispersion check. Every algebra product must match
the scalar result bit for bit.

The suite rejects 24 dense Python faults, 6 Pauli-word faults and 9 faults
per native backend. Mutations include a flipped orientation, reversed
spatial signs, an off-shell mass, truncated data, and a high-bit change
in the last SIMD lane. Each must fail at its designated check.

`make bench` verifies the kernels before timing dense multiplication.
It rotates backend order across seven samples of 131,072 matrices and
reports median nanoseconds per matrix and speedup over scalar. Input
generation and output checks run outside the timed region. Only timing
statistics use floating point. Results depend on the processor and compiler.

Licensed under [Apache-2.0](LICENSE).
