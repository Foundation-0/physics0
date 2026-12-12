# Exact quantum harmonic oscillator certificates

The bosonic commutator is the identity on every interior level of a truncated
Fock ladder. On the last level it is $1-d$, where $d$ is the matrix dimension.
That one entry cancels the entire interior trace. This is the finite-dimensional
Wintner–Wielandt obstruction in the oscillator basis.

This repository checks the quantum harmonic oscillator identities with integer matrices and
rational moments in units $\hbar=m=\omega=1$. [Derivations](DERIVATIONS.md)
give the arguments for arbitrary levels, dimensions and positive rational
parameters. The [data](data/) contain 971 reproducible examples.

## Run the checks

Use Python 3.10 or newer, Make and a C11 compiler with the sanitizer runtimes
and compiler flags in the [Makefile](Makefile). The reference build uses Linux
and GCC. Python uses only the standard library.

```sh
make check
```

The command sets `OMP_NUM_THREADS=1`, runs Python under `-I -B`, `-I -O -B` and
`-I -B -W error`, and compares all native rows with exact Python results.
It then runs the C verifier under ASan and UBSan and benchmarks the optimised
build. Runtime CPU detection selects the widest supported implementation.
A machine without AVX2 or AVX-512F can run the scalar checks.

| Command | Scope |
| --- | --- |
| `python3 -I -B verify.py` | Verify the certificates and manifest without compiling C |
| `make data` | Regenerate the nine JSONL files and [SHA256SUMS](SHA256SUMS) |
| `make sanitize` | Check all available implementations with both sanitizers |
| `make bench` | Verify and time the three kernels together |
| `./build/verify --dump` | Emit the selected implementation's integer results after verification |

Verification regenerates the data in memory and requires byte equality even
if a changed file has a matching checksum. JSON rationals use reduced strings
such as `"1/2"`. Hermite coefficients start at the constant term.

## What the certificates establish

| Records | Exact check |
| --- | --- |
| [64 Fock levels](data/fock.jsonl) | Factorial metric, adjoint, commutator, number, energy, virial theorem and Heisenberg slack $n(n+1)$ |
| [31 truncations](data/boundary.jsonl) | Every diagonal entry for $2\le d\le32$, trace zero and top defect $-d$ |
| [21 polynomials](data/hermite.jsonl) | Three-term recurrence and Rodrigues differentiation agree through degree 20, including parity, Appell and differential identities |
| [289 inner products](data/gram.jsonl) | All ordered pairs through degree 16 give $2^n n!\,\delta_{mn}$ under the normalised Gaussian weight |
| [164 number distributions](data/statistics.jsonl) | Mandel $Q=0$ for coherent states, $-1$ for positive Fock levels and $\bar n$ for thermal states |
| [66 squeezes](data/squeezing.jsonl) | Canonical commutator and variance product $1/4$ |
| [200 Bogoliubov tests](data/mixing.jsonl) | 66 canonical maps and 134 exact commutator defects |
| [132 impossible pairs](data/subheisenberg.jsonl) | Each proposed variance product below $1/4$ forces a negative squared norm |
| [4 binary32 witnesses](data/binary32.jsonl) | Two sign reversals and two overflows in expanded Hermite evaluation |

The positive rational grid contains the distinct $p/q$ with $1\le p,q\le10$
and the three values $1/257$, $577/408$ and $257$. The functions in
[states.py](certs/states.py) also accept parameters outside this grid.

## Cancellation in binary32

Both inputs below are exactly representable. Summing monomials in ascending
degree rounds each power, coefficient, product and addition separately to
nearest, ties to even. Integer Horner evaluation and the rational recurrence
agree exactly. The table rounds the reference values for display.

| Degree | Input | Reference | Expanded binary32 | Relative error |
| --- | --- | ---: | ---: | ---: |
| 16 | 3331325/1048576 | −29584.100506 | +14155776 | 479.49 |
| 20 | 219405/65536 | −50464256.377500 | +57982058496 | 1149.97 |

The leading terms at $H_{16}(160)$ and $H_{20}(48)$ overflow binary32.
The verifier checks each rounding step by exact dyadic arithmetic and binary32
packing. These witnesses depend on evaluation order.

## Native verification and timing

Each sweep covers **2,473 rows**. The [C kernels](native/engine.c) evaluate
1,418 Hermite values with two derivatives, 31 commutator traces and 1,024
rational squeezing identities. The [C verifier](native/verify.c) constructs
its own references. The [Python comparison](certs/native.py) uses the stored
polynomials, commutator diagonals and rational squeeze coefficients.

Scalar, AVX2 and AVX-512F must agree bit for bit with the reference on each
supported path. The verifier flips all 64 bits individually in each of three
output words per row, giving 474,816 faults per implementation. Python tests
62 algebraic mutations covering every dataset field, 19 storage faults,
six invalid arguments and three changes to the native output.

The benchmark rotates implementation order and reports median nanoseconds
per row and speedup over scalar across seven samples of 1,024 sweeps.
Timing excludes reference construction, output checks, fault injection and
I/O. The build disables automatic vectorisation for the scalar baseline. Results depend on the host and its load.

[Apache-2.0](LICENSE)
