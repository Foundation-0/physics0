# Schwarzschild geodesic certificates

An equatorial timelike circular geodesic exists exactly when $r>3M$.
Its radial stability changes at $6M$, while its binding energy changes sign
at $4M$. The null circular geodesic at $3M$ is unstable. At $2M$ the
ingoing metric is regular and the stationary Killing vector becomes null.

[Derivations](PROOFS.md) give the domain and sign argument for each result.
[The native verifier](native/README.md) checks eight integer outputs per row
against independent rational answers.

## Reproduce

Run on Linux with Python 3.10 or later, Make, `sha256sum`, `sed` and a C11
compiler supporting the flags in the [Makefile](Makefile), including ASan
and UBSan. Python uses only the standard library. No network access is needed.

```sh
make check
```

This checks the six SHA-256 digests, regenerates the data in memory, runs the
Python verifiers under `-I -B`, `-I -O -B` and `-I -B -W error`, then tests
sanitised and optimised C builds. Runtime CPU detection selects the widest
supported kernel and tests every available implementation. A nonzero
residual, differing bit or surviving injected fault fails the run.
`OMP_NUM_THREADS=1` is set by the Makefile.

- `make bench` times scalar, AVX2 and AVX-512F where available. It reports
  median nanoseconds per row and speedup relative to scalar.
- `make regenerate` replaces the JSONL files and [manifest](data/SHA256SUMS).
- `make clean` removes the build directory.

## What the checks establish

Use $G=c=1$, $M>0$, $f=1-2M/r$, $\kappa=1$ for timelike geodesics and
$\kappa=0$ for null geodesics. With $J=L^2$ the radial equation is

$$
E^2=\dot r^2+V(r),\qquad V(r)=f(r)(\kappa+J/r^2).
$$

Differentiating **at fixed angular momentum** and then imposing timelike
circularity gives

$$
J=\frac{Mr^2}{r-3M},\quad E^2=\frac{(r-2M)^2}{r(r-3M)},\quad
\Omega^2=\frac{M}{r^3},\quad V''=\frac{2M(r-6M)}{r^3(r-3M)}.
$$

The third power of $r$ in the last denominator matters. At $M=1,r=8$
the exact second derivative is $1/640$. Using a fourth power gives $1/5120$.

| Radius | Certificate |
|---|---|
| $0<r<2M$ | In the black-hole interior every nonzero future causal tangent has $\dot r<0$. |
| $2M$ | The ingoing radial block has determinant $-1$ and $K=3/(4M^4)$. |
| $2M<r\le 3M$ | No nonnegative $J$ solves timelike stationarity. |
| $3M$ | The photon sphere has critical $b^2=27M^2$. |
| $3M<r<4M$ | Timelike circular orbits are unstable and unbound. |
| $4M$ | Marginal binding occurs at $E^2=1$, $J=16M^2$. |
| $4M<r<6M$ | The orbits are bound and unstable. |
| $6M$ | The ISCO has $E^2=8/9$, $J=12M^2$, $V'=V''=0$ and $V'''>0$. |
| $r>6M$ | The fixed-$J$ potential has a strict local minimum. |

[identities.py](identities.py) reduces 26 Laurent polynomial identities
to zero coefficient by coefficient. Positivity of the remaining factors
extends the sign results across the stated intervals. The finite grids
exercise separate implementations of those calculations.

| Data | Rows | Independent check |
|---|---:|---|
| [geometry](data/geometry.jsonl) | 60 | [Metric derivatives, Riemann contraction, Ricci tensor, coordinate changes and causal cone](geometry.py) |
| [orbits](data/orbits.jsonl) | 85 | [Stationarity, binding and three fixed-$J$ derivatives](verify.py) |
| [rays](data/rays.jsonl) | 120 | Photon maximum, radial limit and capture threshold |
| [tracks](data/tracks.jsonl) | 245 | Geodesic accelerations, normalisation and both Killing derivatives |
| [observables](data/observables.jsonl) | 60 | Static redshift, leading light bending, one-way Shapiro delay and 1PN perihelion advance |
| [native](data/native.jsonl) | 4,099 | [Scalar and vector integer kernels](native/engine.c), including incorrect candidate values |

[generate.py](generate.py) imports no verification code. No verifier
imports the generator or another project module. Each object stores reduced
rational strings and uses `null` for undefined quantities. Native rows are
integer arrays. The Python tests reject 18,087 mutations per mode across the
five object datasets and eight embedded binary32 witnesses. The native tests
also inject input errors, corrupt each output bit and reject malformed batches.

The redshift identity is exact for static observers. For the weak-field
effects the certificates cover the indicated expansion coefficients.
The Shapiro certificate checks both the prefactor and the argument of the
logarithm, leaving the logarithm unevaluated.

## Binary32 cancellation

[drift.py](drift.py) rounds each operation to nearest with ties to even.
With $M=115$, $J=12M^2$ and $E^2=8/9$, the exact radial residual is
$-(r-6M)^3/(9r^3)$. At $r=6M(1\pm10^{-5})$ binary32 returns
$\pm2^{-24}$, reversing both signs. Separate witnesses reverse the
circular stability sign and the near-horizon radial sign. At
$r=2(1\pm10^{-8})$ with $M=1$ both stored radii equal 2 and the lapse
rounds to zero.

[Apache-2.0](LICENSE)
