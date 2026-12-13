# Exact certificates for the torque-free rigid body

This repository checks inertia realizability, the parallel-axis theorem, the
Euler top, Poinsot bounds and intermediate-axis instability. It uses integer
polynomial identities and rational witnesses. The [proofs](PROOFS.md) give
the general arguments, including a heteroclinic orbit and an unbounded
explicit-Euler trajectory.

## Run

```sh
make check
```

Use Python 3.10 or later, Make, `sha256sum` and a C11 compiler with the
address and undefined-behavior sanitizers on Linux. Python uses only the
standard library. No network access is needed. The build sets
`OMP_NUM_THREADS=1` and runs the following checks.

* Verify [SHA256SUMS](SHA256SUMS) and reproduce all four datasets in memory.
* Run the generator and Python checks under `-I -B`, `-I -O -B` and
  `-I -B -W error`. Every check uses explicit failure paths.
* Compile with `-std=c11 -Wall -Wextra -Werror -Wpedantic`. Compare every
  native output, run fault injections and benchmark the available kernels.
* Repeat the native checks under ASan and UBSan. Send damaged files through
  both executables and the Python readers.

`make python`, `make bench` and `make sanitize` run individual suites.
`make data` replaces the datasets and manifest. `make clean` removes the
executables.

## Certificates

| Dataset | Rows | Independent checks |
|---|---:|---|
| [inertia](data/inertia.jsonl) | 128 | Gram matrices, all principal minors, inverse realization, triangle gaps, Steiner shift and trace minimum |
| [euler](data/euler.jsonl) | 256 | Both first integrals, extremal eigenspaces, linearization, energy–Casimir forms, separatrix and Euler drift |
| [rotations](data/rotations.jsonl) | 64 | Full implicit midpoint witnesses and three rational axis steps from the same start, including the Poisson Jacobian |
| [native](data/native.jsonl) | 8,195 | Integer triangle gaps, Poinsot bounds, two scalar triple products, three stability numerators and a separatrix residual |

[generate.py](generate.py) shares no implementation with the verifiers.
The first three files contain JSON objects with reduced rational strings.
[verify_inertia.py](verify_inertia.py) uses cross-product Gram factors and
recovers centered masses by rational elimination.
[verify_euler.py](verify_euler.py) expands conservation, support-plane and
spectral identities coefficient by coefficient.
[verify_rotations.py](verify_rotations.py) solves the Cayley matrix equations
by elimination. The generator uses planar half-angle formulas.

For body angular momentum $L=I\omega$, write $E=2T$ and $C=L\cdot L$.
The Hamiltonian is $T=E/2$ and the Lie–Poisson Casimir is $C$. The
continuous flow and full midpoint witnesses conserve both. The split scheme conserves
$C$ exactly. Its energy changes on 62 of 64 records. The midpoint witnesses
come from rational midpoints, so they require no assumption that a general
implicit step has a rational solution.

The datasets include degenerate states and impossible inertia triples.
The energy and stability algebra uses positive moments. The native sweep
classifies each triple by its triangle gaps.
Strict stability signs require three distinct moments and nonzero spin.

## Native engine

[native/verify.c](native/verify.c) reads one compact array per line.
The first seven signed integers are $I_1,I_2,I_3,\omega_1,\omega_2,\omega_3,\Omega$.
The remaining eleven are the expected outputs in this order.

1. Three triangle gaps $\operatorname{tr}(I)-2I_k$.
2. $C-I_1E$ and $I_3E-C$.
3. $\omega\cdot(L\times\omega)$ and $L\cdot(L\times\omega)$.
4. The signed numerators of $\lambda_k^2$ with denominators
   $I_2I_3,I_1I_3,I_1I_2$.
5. $I_2E-C$, including both signs and non-axial zeros.

The reader enforces $1\le I_1<I_2<I_3\le1000$, $|\omega_j|\le1000$
and $1\le|\Omega|\le1000$. Each component of $L$ is bounded by $10^6$.
Each component of $L\times\omega$ is a moment difference times two
velocities, bounded by $10^9$. The SIMD kernels use signed 32-bit factors
with full 64-bit products. They keep the individual energy terms separate
before multiplying by a moment, since their sum can exceed a signed 32-bit
word. Absolute partial sums are bounded by $3\cdot10^{15}$.

On x86, runtime CPU feature checks select the supported target functions.
The scalar baseline disables automatic vectorization. AVX2 uses four
64-bit lanes and AVX-512F uses eight. Each kernel checks 90,145 outputs
and prefix lengths 0 through 17 with guards after the last active lane.
The benchmark reports median process CPU time over nine rounds of 256
batches, rotating the execution order. It excludes input parsing and
comparison. Timings depend on the host.

## Fault coverage

* The Python checks reject 188 mutations across the three suites, including
  field changes, missing entries, sign errors and improper rotations.
* The C reader rejects 15 malformed records. Each kernel must detect 7,744
  single-bit faults over all 11 outputs in the first eight and last three
  rows.
* [test_files.py](test_files.py) checks six damaged Python fixtures and 24
  damaged native files per executable. It changes every field of the final
  native record individually and tests truncation, extra data, embedded
  nulls, oversized lines and integer overflow.

Licensed under [Apache-2.0](LICENSE).
