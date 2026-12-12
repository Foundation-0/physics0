# Fokker–Planck and Langevin fluctuation certificates

A stationary density can carry a persistent probability current. On a
three-state ring with clockwise rate 2 and reverse rate 1, the uniform
distribution is stationary. Each clockwise edge carries current $1/3$,
the cycle ratio is $8$, and the entropy production rate is
$\log 2 \ge 2/3$ in units of $k_B$ per unit time.

The [exact verifier](scripts/verify.py) checks this example alongside
reversible lattices, Gaussian stationary states and diffusion steps.
All certificate arithmetic uses integers and reduced fractions.
[Derivations](docs/identities.md) give the general identities and the
assumptions behind each counterexample.

## Reproduce

Use Python 3.10 or later with its standard library, GNU Make, `sha256sum`,
`cmp` and a C11 compiler with the target attributes, intrinsics and
sanitisers used in the [native build](native/README.md). On Linux, run

```sh
make check
make bench
```

`make check` sets `OMP_NUM_THREADS=1`, checks the manifest, regenerates
the records in memory and compares every byte. It runs the Python programs
under `-I -B`, `-I -O -B` and `-I -B -W error`, then runs the native tests
in optimised and combined AddressSanitizer/UndefinedBehaviorSanitizer builds.
A failed check exits nonzero. The tests leave tracked files unchanged.

## Certificates

| File | Rows | Verified quantities |
| --- | ---: | --- |
| [ou.jsonl](data/ou.jsonl) | 42 | Mean and covariance ODEs, positive definiteness, Lyapunov residual, Einstein diffusion, Gibbs covariance and Gaussian current in dimensions 1–4 |
| [discrete.jsonl](data/discrete.jsonl) | 180 | Mean, variance, fixed point and signed-lag autocovariance for rational multipliers, up to step 256 |
| [graph.jsonl](data/graph.jsonl) | 52 | Master equation, edge currents, 96 fundamental cycles, quadratic decay and rational entropy bounds |
| [noise.jsonl](data/noise.jsonl) | 90 | Itô and Stratonovich drifts and interior stationary modes for affine noise |
| [cfl.jsonl](data/cfl.jsonl) | 72 | Simplex preservation, negative spike updates and the alternating mode on even periodic chains |

The [producer](scripts/generate.py) and verifier share no executable code.
For example, the producer evolves the variance by recurrence. The verifier
checks the closed form. For graphs, the producer constructs stationary
fluxes. The verifier rebuilds the generator and walks each fundamental cycle.
Each JSON line holds one record. Rational fields are reduced strings such
as `"-3/4"` or `"2"`. Dimensions, steps, lags and vertex indices are
integers. `SHA256SUMS` covers the data, sources, documentation and build
files. [Field definitions](docs/identities.md#reading-a-record) specify the conventions.
After intentional changes, `make regenerate` writes the data and
`make seal` replaces the manifest.

Further checks enumerate the 64 directed supports on three vertices
and 729 complete three-state chains with each rate in $\{1,2,3\}$.
Directed spanning-tree sums give independent stationary probabilities.
Of those chains, 93 satisfy detailed balance. The verifier tests 508
corruptions, including individual field changes on representative records.
The [Kramers checker](scripts/kramers.py) adds 81 cases and 567 mutations.

## Normalisations and limits

- For $D=BB^\top$ and white noise of covariance $2I\delta$, the stationary
  equation is $AS+SA^\top=2D$. With $A=K/\gamma$ and $D=(k_BT/\gamma)I$,
  the covariance is $S=k_BT K^{-1}$. Setting $K=\gamma^2 I$ yields
  $S=(k_BT/\gamma^2)I$. [Kinetic equipartition](docs/kramers.md) uses mass.
- With $u_i=p_i/\pi_i$ and $\chi^2=\sum_i\pi_i(u_i-1)^2$, reversible decay
  is $-\dot\chi^2=2\sum_{i<j}\pi_iW_{ij}(u_i-u_j)^2$. The verifier checks
  the sign of logarithmic entropy production through rational bounds.
- The mode shift for affine multiplicative noise assumes interior maxima.
  Reflecting boundaries can fix both peaks at the same endpoint.
- Above $2r\Delta t=1$ a spike excites an unbounded alternating mode on an
  even periodic lattice. Growth depends on the spectrum and the initial
  condition. A reflecting path can lose positivity while remaining bounded.

## Native verification

The independent C11 engine generates bounded integer batches for the
$2\times2$ Lyapunov residual, discrete variance, triangle cycle products
and weighted Dirichlet sums. Runtime CPU detection selects supported
paths. Each available scalar, AVX2 and AVX-512F implementation must match
the independent reference bit for bit on 7,217 rows, 16 slice lengths
and 29,899 input mutations. The comparator also faces 512 output bit flips.

`make bench` first verifies the results, then reports median process time
per combined row and speedup relative to scalar. The benchmark reuses the
same batch in memory. Results depend on the machine and compiler.
[Arithmetic bounds and timing protocol](native/README.md) describe the
fixed input domain.

Licensed under [Apache 2.0](LICENSE).
