# Maxwell conservation certificates

Exact arithmetic makes a useful control for time stepping and changes of
reference frame. This suite checks discrete Maxwell identities on staggered
Yee grids, transforms electromagnetic fields over the rationals, and verifies
guide modes and scattering bounds. A separate C11 kernel advances periodic
two-dimensional TMz fields in fixed point.

The [81 records](data/certificates.jsonl) include both valid solutions and
counterexamples. Each comparison of exact quantities requires equality.
Floating-point arithmetic appears in the cancellation and drift experiments
and in the benchmark.

## Reproduce

Use Linux, Python 3.10 or newer, a C11 compiler, Make, Git and
`sha256sum`. The Python code uses only the standard library. All calculations
run locally on one thread.

```sh
make integrity    # Check the file list and SHA-256 digests in a Git checkout
make verify       # Replay the entire record set with Python
make test         # Build both C libraries and run the 43 tests
make parity       # Replay, test and benchmark in all three Python modes
make bench        # Time just the TMz comparison
```

The three modes are `python3 -I -B`, `python3 -I -O -B` and
`python3 -I -B -W error`. The build uses
`-O3 -std=c11 -Wall -Wextra -Werror`. Runtime dispatch exposes the scalar
path and each available AVX2 or AVX-512F path. The tests also exercise a
separately compiled scalar-only library.

## Conservation and stability

For unit permittivity and permeability, the checker multiplies the discrete
divergence and curl matrices and checks every coefficient. It then tracks
magnetic divergence in each cell and the integrated leapfrog energy

$$
W_n=\tfrac12\lVert E^n\rVert^2+
\tfrac12\langle H^{n-1/2},H^{n+1/2}\rangle .
$$

| Grid and boundary | Steps | $W_0=W_N$ | Max divergence change | Max energy change |
|---|---:|---:|---:|---:|
| $3^3$ periodic | 6 | 41963161/2000 | 0 | 0 |
| $3^3$ perfect electric conductor | 6 | 7961933/1000 | 0 | 0 |
| $3^3$ periodic with initial magnetic charge | 6 | 8395501/400 | 0 | 0 |
| $2^3$ periodic | 32 | 5589607/1000 | 0 | 0 |

The charge perturbation retains maximum absolute divergence 1. All other
exact runs start and remain divergence-free. In the 32-step case at
$S=999/1000$, binary32 drifts by about $5.72\times10^{-4}$ in divergence
and $1.74\times10^{-2}$ in energy. Binary64 drifts by
$8.74\times10^{-13}$ and $4.13\times10^{-11}$.

The spectral CFL threshold is $S^2=(c\Delta t)^2\sum_i\Delta x_i^{-2}\le1$.
In one, two and three active dimensions the alternating mode reaches
amplitude greater than 1,095,080 in 128 steps at $S=1001/1000$.
**Equality is marginal.** At $S=1$ a repeated root permits linear growth
to 257 in the same test. The [discrete derivation](docs/yee.md) gives
the polynomial, boundary assumptions and arithmetic order.

## Relativity, guides and scattering

| Records | Exact check | Witness |
|---:|---|---|
| 15 | Yee, drift and CFL experiments | Four rational rollouts, two rounded runs and nine mode tests |
| 10 | Lorentz transformations and speed limits | Six proper transforms or compositions and four rejected speeds |
| 18 | Rectangular PEC guide | For sides 2 and 1, TE10 has $k_c^2/\pi^2=1/4$. TE01 and TE20 tie at 1 |
| 7 | Two-port scattering over $\mathbb Q(i)$ | A forged reciprocal splitter has unit column norms but passivity minor $-576/625$ |
| 20 | Single multipole absorption and scattering | Order $\ell$ has maximum normalized absorption $(2\ell+1)/4$ |
| 11 | Fixed-point TMz histories | Periodic shapes from $1\times1$ through $97\times61$ |

The [Lorentz checks](docs/lorentz.md) transform the antisymmetric tensor
and preserve both $I_1=E^2-c^2 B^2$ and $I_2=E\cdot B$ at every step.
They include null fields and explicit boosts to pure electric and magnetic
frames. The perpendicular reduction requires rational $\gamma$.

With $t=999999/1000000$, the boost has
$\gamma=1999998000001/1999999$. For $c=1$, $E_y=65537/512$ and
$B_z=-65535/512$, the exact transformed invariant is **1**.
Rounding the transformed components to binary64 gives equal magnitudes
of 255999872 and an invariant of **0**.

The [guide and scattering calculations](docs/scattering.md) factor out
$\pi^2$ from squared wavenumbers and test independent, power-normalized
channels. The multipole bounds apply per uncoupled channel.

## Kernel measurements

One single-threaded run on x86-64, with 257 × 256 cells and eight steps,
gave the following medians. All three C paths matched the integer oracle
with **zero differing bits**. Peak resident memory was 56,448 KiB.

| Path | ns per cell-step | Speedup over Python | Speedup over scalar C |
|---|---:|---:|---:|
| Python integers | 659.364 | 1.00× | — |
| Scalar C | 2.889 | 228.27× | 1.00× |
| AVX2 | 1.087 | 606.80× | 2.66× |
| AVX-512F | 0.731 | 902.00× | 3.95× |

After one warm-up per path, `bench.py` takes three Python and eleven C
measurements. Timings cover the updates, including Python list allocation
and one native call per C rollout. Seed construction, buffer conversion
and result comparisons are outside the timed intervals. Speed depends on
the machine, compiler and interpreter.

The [native interface](docs/native.md) fixes $c=1$, unit spacing and
$\Delta t=1/2$. Each update must fit its signed 32-bit plane exactly.
Discard working buffers on a numeric error. The independent C verifier
checks both time levels and the full 64-bit divergence array. The tests
also embed the integer state in a rational three-component Yee grid.

## Verification boundary

`certify.py` recomputes a fixed set of witnesses, checks their physical
claims and compares canonical JSON Lines byte for byte. It reads each
line with a size limit and rejects extra input. This is a replay check for
this corpus. Use `python3 -I -B certify.py --check FILE` to check a copy.
The mathematical arguments in the linked notes describe which results
extend beyond the recorded grids and fields.

The tests kill **120/120** single-site source mutations against fixed
records, independent component values and mathematical guards. They reject
**906/906** distinct corrupt files, covering every one of the 886 fields and
20 structural or encoding changes. The counts describe this test set.

To update the fixtures, run `make records`, review the changes, stage new
files, then run `make checksums`. The manifest covers every tracked file
except itself. Run `make integrity` and `make parity` before committing.

[MIT license](LICENSE)
