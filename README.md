# Exact certificates for relativistic kinematics

This repository checks four-momentum conservation, Lorentz boosts, Doppler
shifts, aberration, Compton scattering and particle-creation thresholds.
The metric is $(+,-,-,-)$ and $c=1$. The [derivations](MATHEMATICS.md)
specify the domains, sign conventions and equality cases.

## Run

Use Python 3.10 or later, Make, `sha256sum`, `cmp` and a Linux C11 toolchain
with target attributes, AddressSanitizer and UndefinedBehaviorSanitizer.
No third-party Python packages or network access are needed.

```sh
make check
make bench
```

`make check` sets `OMP_NUM_THREADS=1` and runs the Python programs under
`-I -B`, `-I -O -B` and `-I -B -W error`. It verifies [SHA256SUMS](SHA256SUMS),
checks byte-for-byte regeneration and tests both optimized and sanitized native
builds. The default target never rewrites the tables. Use `make regenerate`
to replace them and the manifest, or `make clean` to remove build products.

## What gets checked

* [identities.py](identities.py) expands 29 denominator-cleared polynomial
  identities over the integers. Each residual must have no nonzero coefficients.
  The sign arguments in the derivations turn the equalities into bounds.
* [generate.py](generate.py) constructs 11,304 records. [verify.py](verify.py)
  imports no generator code. It checks the ordered input grid, reconstructs
  boosts in light-cone coordinates and evaluates scattering invariants from
  four-vectors. It rejects 336 mutations, including altered components,
  malformed rationals, duplicate records and omissions.
* [witnesses.py](witnesses.py) tests Galilean addition, a hypothetical
  faster-than-light exchange and binary32 cancellation. The last experiment
  encloses the exact energy gap by rational inequalities. The programs also
  detect 29 coefficient changes and nine witness corruptions.
* The [native engine](native/README.md) generates 83,521 independent cases.
  Scalar C11, AVX2 and AVX-512F produce 19 signed 64-bit columns per case.
  Runtime feature detection selects supported kernels. Each must agree bit
  for bit with scalar and reject 75 input changes and 1,216 output bit flips.
  [reference.py](reference.py) independently calculates 256 rows using
  rational arithmetic for comparison with both native builds.

`make bench` reports median nanoseconds per row and speedups over scalar for
the kernels available on the current CPU. Timing excludes data generation,
validation and file I/O.

## Tables

Each line is a compact JSON object with sorted keys and a final LF.
Scalars are reduced fraction strings such as `"-3/5"` or `"2"`.
Vectors use the order $[E,p_x,p_y,p_z]$. The tables exercise the formulas
on a finite grid. The polynomial identities hold independently of that grid.

| File in `data/` | Rows | Contents |
| --- | ---: | --- |
| `boosts.jsonl` | 315 | 35 boosts of nine timelike, null, spacelike and zero vectors |
| `velocities.jsonl` | 1,225 | Ordered rational speed pairs, strict gap and squared Doppler factors |
| `rapidity.jsonl` | 1,225 | Generator composition and positive rational Doppler factors |
| `photons.jsonl` | 2,380 | 68 directions per boost, frequency ratio and solid-angle Jacobian |
| `compton.jsonl` | 2,448 | 36 mass and energy pairs, outgoing momenta, shift, edge and invariants |
| `thresholds.jsonl` | 36 | Pair production on a target and antiproton production in two geometries |
| `forbidden.jsonl` | 3,675 | Absorption, emission and vacuum pair obstructions for moving particles |

Licensed under [Apache-2.0](LICENSE).
