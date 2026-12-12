# Exact Hagen–Poiseuille flow, Stokes dissipation and MAC projection

This repository checks steady incompressible Stokes and Navier–Stokes
profiles, discrete pressure projection and minimum viscous dissipation.
The Python verifiers use rational arithmetic. The native kernels use
bounded, integer-scaled stencils with 64-bit results.

## Run

Use Linux, Python 3.10 or newer, Make and a C11 compiler with address
and undefined-behavior sanitizers. The Python scripts use only the
standard library. On x86 the compiler must support per-function target
attributes and runtime CPU feature detection.

```sh
make check
make bench
```

`make check` sets `OMP_NUM_THREADS=1`, regenerates the corpus in memory
and checks every byte and SHA-256 digest. It runs the verifiers and
mutation tests under `python3 -I -B`, `python3 -I -O -B` and
`python3 -I -B -W error`. It also checks the optimized and sanitized
C builds. No network access is required. Use `make regenerate` to
rewrite the data and [manifest](SHA256SUMS).

## Certificates

| Records | What the verifier checks |
| --- | --- |
| [79 flows](data/flows.jsonl) | Momentum as a function of position, boundary data, flux, traction, work, dissipation and 32 adverse-gradient cases |
| [10 grids](data/mac.jsonl) | MAC adjoint matrices, exact projection, five periodic pressure obstructions and five moving-lid Stokes minima |
| [8 roundoff witnesses](data/drift.jsonl) | Binary32 and binary64 residuals for slender channels and anisotropic face grids, replayed with exact rounding |

**Hagen–Poiseuille flow.** The unit-width channel has $Q=GH^3/(12\mu)$ and the pipe
has $Q/\pi=GR^4/(8\mu)$. For fixed walls $GQ-\Phi=0$. With a moving wall
the balance includes its signed power. In Couette–Poiseuille flow with $G<0$ and upper
wall speed $U>0$, the lower shear changes sign at $U=-GH^2/(2\mu)$.
Annular identities retain $\log(b/a)$ symbolically and compare rational
coefficients. [Profiles, sign conventions and proofs](docs/flows.md)

**Helmholtz–Hodge projection.** The staggered gradient satisfies $G=-D^T$.
The split $w=u+Gp$ has $Du=0$, $u^TGp=0$ and an exact Pythagorean
energy identity. On an even-by-even periodic grid the composed central
differences miss four independent pressure modes, including
the checkerboard $(-1)^{i+j}$. MAC misses only constants.

**Helmholtz–Stokes minimum.** For fixed wall velocities the linear
cross-term vanishes. On each of five grids the verifier constructs a
basis of the entire divergence-free space with homogeneous wall data.
All 36 pivots of the restricted dissipation forms are positive. Every
nonzero perturbation in these spaces strictly increases dissipation.
[Discrete proofs and ranks](docs/mac.md)

**Roundoff.** For the periodic 4 × 3 example with $h_y/h_x=4096$,
the corrected field has maximum absolute divergence 4.5712890625 in
binary32, about $8.51\times10^{-9}$ in binary64 and exactly zero over
the rationals. [Inputs, arithmetic order and results](docs/drift.md)

## Independent checks

The [generators](scripts/generate.py) and [verifiers](scripts/verify.py)
share no project code. Closed forms are checked by differentiation and
integration. Linear solves are checked by local equations, ranks and
quadratic forms. The 92 Python corruption tests
include direct edits to decoded records that bypass the checksum gate.

The [C11 engine](native/README.md) checks divergence, curl, adjoint
pairings, wall shear, momentum and work against independent references.
It compares every output bit for scalar and all supported AVX2 and
AVX-512F paths, including partial batches. It injects 176 faults per
path. Python independently recomputes
13,312 integers from a full native batch. `make bench` reports median
time per cell or profile node and speedup relative to scalar on the
current machine.

Licensed under [Apache-2.0](LICENSE).
