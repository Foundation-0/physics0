# Blackbody radiation certificates

This repository checks exact bounds for the Planck spectrum, its classical
and Wien limits, and the two Wien displacement peaks. It also derives the
Stefan–Boltzmann law and checks photon-gas thermodynamics.

For $x=h\nu/(k_B T)>0$, the dimensionless spectra satisfy

$$
0 < x^3 e^{-x} < \frac{x^3}{e^x-1} < x^2.
$$

The [proofs](PROOFS.md) establish the claims on their full domains.
The executable checks cover explicit rational witnesses and polynomial
identities. Only the floating-point experiments and benchmark timings
use floating-point arithmetic.

## Reproduce

Use a Linux system with Python 3.10 or newer, Make, `sha256sum`, `cmp`,
GMP development headers and a C11 compiler supporting the flags in the
[Makefile](Makefile), ASan and UBSan. The vector paths also require
x86 target attributes and runtime CPU feature detection.

```sh
make check
make bench
```

`make check` sets `OMP_NUM_THREADS=1`, checks [SHA256SUMS](SHA256SUMS),
regenerates all six tables in memory and verifies all 587 rows. It requires
identical output under `python3 -I -B`, `python3 -I -O -B` and
`python3 -I -B -W error`. It builds and runs both an optimized executable
and a second executable instrumented with ASan and UBSan.

`make bench` reports median nanoseconds per row and speedup over scalar
for the integer kernels. It excludes setup and rational interval construction.
The executable runs every supported path and reports the engines it used.
See [native arithmetic and timing](native/README.md) for ranges and method.

## What is checked

| Table | Rows | Test |
| --- | ---: | --- |
| [Spectra](data/spectrum.jsonl) | 276 | Disjoint Taylor enclosures from $10^{-16}$ to $128$ |
| [Peaks](data/peaks.jsonl) | 4 | Strict derivative signs at both ends of both brackets |
| [Series](data/series.jsonl) | 17 | Every coefficient of the Cauchy product through degree 16 |
| [Moments](data/moments.jsonl) | 15 | Gamma integrals and eight even zeta values through $\zeta(16)$ |
| [States](data/states.jsonl) | 256 | Potentials, derivatives, heat capacities and adiabatic pairs |
| [Cutoffs](data/uv.jsonl) | 19 | Integer cube-root ceilings, including either side of perfect cubes |

* The frequency peak lies in $(2.8214393,2.8214394)$ and the wavelength
  peak in $(4.9651142,4.9651143)$ in their respective dimensionless variables.
  Their ratio $x_\lambda/x_\nu$ exceeds $1.759$.
* The Planck integral is $6\zeta(4)=\pi^4/15<6.5$. Two independent
  rational tail enclosures of $\zeta(4)$ have width below $10^{-20}$
  and contain the interval obtained from Machin's formula.
* The Rayleigh–Jeans integral grows as $X^3/3$. Wien's integral is 6,
  missing more than 7.6% of the Planck flux.
* At fixed radiation pressure, temperature is fixed even as enthalpy
  varies. Infinite isobaric heat capacity denotes this singular response.

## Independence and fault tests

[generate.py](generate.py) uses a forward Taylor recurrence, a Bernoulli
triangle and integer bisection. [verify.py](verify.py) uses Horner
evaluation, integer remainder identities, formal inversion, Fourier
boundary terms and cube inequalities. Neither imports the other.
`make regenerate` rewrites the tables and manifest. Fractions are reduced
strings. A null coefficient in the moment table keeps an odd zeta value
symbolic. In the state table `u` stores total energy $U$.

The verifier alters every field of every row after parsing. It also
tests paired corruptions that preserve normalization and faults in the
tail and flux bounds, for 4,145 rejected mutations. [floating.py](floating.py) checks binary64
cancellation at $10^{-8}$ and binary32 overflow at $90$ against exact
rational intervals, including twelve corrupted observations.

The C11 verifier constructs independent batches of 4,096 spectral points
and 4,096 state pairs. It compares all signed margins, residuals and flags
byte for byte across scalar, AVX2 and AVX-512F, including 49,160 corrupted
rows per engine.

Licensed under [Apache-2.0](LICENSE).
