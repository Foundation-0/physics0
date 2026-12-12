# Compressible shock certificates

An expansion shock can conserve mass, momentum and energy exactly while
violating the second law. This repository makes that distinction executable.
It checks plane shocks in a calorically perfect gas, sonic choking and
finite-volume conservation. Python uses integers and fractions. A separate
C11 verifier checks the same records by integer cross multiplication.

## Run

Use a POSIX shell, make, a C11 compiler, Python 3.10 or later and
`sha256sum`. The full check also requires address and undefined-behavior
sanitizers. The numerical code has no third-party library dependencies.
All runs are single-threaded with `OMP_NUM_THREADS=1` and `WEIGHTS=0`.

```sh
make verify      # build, replay both datasets and compare native paths
make test        # 36 test methods
make check       # checksums, replay, three Python modes and sanitizers
make bench       # median CPU throughput and final field hashes
```

The default build uses `-std=c11 -O3 -Wall -Wextra -Werror`. On x86,
compilers with the required target attributes build AVX2 and AVX-512F
functions alongside the portable scalar code. Run `build/flux list` to
see which paths the processor and operating system support.

## Exact results

[The reference grid](data/jumps.txt) has **448 records**. Its 396 compressions
cover four gas indices, 11 normal Mach numbers from 17/16 to 32, three front
speeds and three tangential slopes. There are 132 normal and 264 oblique
cases. The other records are one inadmissible expansion and 51 isentropic
states. Every jump has zero mass, normal momentum, tangential momentum,
total enthalpy, lab momentum and lab energy residuals.

For upstream normal Mach 2, unit upstream sound speed and unit density,
the pressure, density and temperature entries below are downstream ratios
to their upstream values. The density bound is strict at every finite Mach.

| γ | p₂/p₁ | ρ₂/ρ₁ | T₂/T₁ | M₂ₙ² | Prandtl product | Density bound |
|---|---|---|---|---|---|---|
| 5/3 | 19/4 | 16/7 | 133/64 | 7/19 | 7/4 | 4 |
| 7/5 | 9/2 | 8/3 | 27/16 | 1/3 | 3/2 | 6 |
| 4/3 | 31/7 | 14/5 | 155/98 | 10/31 | 10/7 | 7 |
| 2 | 5 | 2 | 5/2 | 2/5 | 2 | 3 |

Both verifiers check the Hugoniot adiabat and the Prandtl product of
shock-relative normal velocities. Oblique shocks can remain supersonic in
total speed. For γ = 7/5, upstream normal Mach 2 and slope 3/4, the downstream
normal Mach squared is 1/3 and the total Mach squared is 5/3.

For isentropic flow the squared area ratio stays rational even for γ = 2.
A [positive polynomial identity](docs/methods.md#choking) proves the unique
minimum at Mach 1 for every positive Mach in the stated gas models.

| γ | T₀/T at Mach 2 | (A/A*)² at Mach 2 | (A/A*)² at Mach 1 |
|---|---|---|---|
| 5/3 | 7/3 | 2401/1024 | 1 |
| 7/5 | 9/5 | 729/256 | 1 |
| 2 | 3 | 2 | 1 |

## Where conservation fails to settle the question

[Reproducible witnesses](data/witnesses.json) cover four failure modes.

* **Expansion.** With γ = 7/5 the normal Mach number goes from 1/2 to
  √7. The fifth power of the entropy proxy ratio is 823543/4194304.
  Entropy decreases despite all six zero residuals. The verifier accepts
  this as a counterexample only under tag `X`.
* **Wrong propagation speed.** In Burgers flow, a 2-to-0 jump stays pinned
  under the backward advective update. Conservative transport gives the
  Rankine–Hugoniot speed 1.
* **Forged density.** A compression at the limiting density ratio or one
  unit above it fails for each of the four gases.
* **Finite precision.** Binary32 rounds Mach 1 + 2⁻²⁵ to unity and loses a
  positive pressure jump. After 1,024 periodic conservative Burgers steps,
  the exact sum of 64 stored binary32 values has increased by 51/8388608.
  Integer rounding emulation and an independent C float run agree.

## Finite volumes

The [rational solver](src/balance.py) checks the boundary term in each
component. The [fixed-point kernel](csrc/flux.c) uses signed 64-bit words,
16 fractional bits and one Rusanov transfer per face. Neighboring cells
use the same rounded integer with opposite signs. Periodic and zero-flux
boundaries therefore preserve every component sum exactly.

In 70 native trajectories, each available path agrees after **every step**.
The long periodic runs cover 2,053 cells and 2,048 steps each for Burgers
and Euler. The Python integer oracle compares 82 complete field snapshots
per path, including both long runs and a sweep of all 65,537 allowed density
values. The observed difference is **0 bits**, with zero drift in each sum.

One single-core run used 4,096 periodic cells, 2,048 steps and the median of
seven CPU times per path. Rates are millions of cell updates per second.
Scalar compilation permits ordinary compiler optimizations. Results depend
on the processor, clock frequency, compiler and cache behavior.

| Equation | Scalar | AVX2 | AVX-512F |
|---|---:|---:|---:|
| Burgers | 437.00 | 1064.68 (2.44×) | 1049.49 (2.40×) |
| Euler | 101.49 | 209.13 (2.06×) | 313.36 (3.09×) |

The fixed-point Euler kernel uses γ = 2 and enforces a bounded state
domain. Zeroing the end fluxes is an algebraic conservation test and
can drive a state outside that domain. Such a step fails. Bit agreement
certifies the specified discrete arithmetic. It gives no convergence or
entropy-stability guarantee for an arbitrary mesh or flow.

## Verification details

`make parity` runs every Python file under `-I -B`, `-I -O -B` and
`-I -B -W error` and compares standard output byte for byte. Timings go to
standard error. The mutation suite detects **239/239** individual source
changes. Both record verifiers reject **5,471/5,471** distinct corruptions.
`SHA256SUMS` covers every tracked file except the manifest itself.

See [equations, record format and solver interface](docs/methods.md) for
the derivations, input bounds and commands to check new records.

Licensed under [Apache-2.0](LICENSE).
