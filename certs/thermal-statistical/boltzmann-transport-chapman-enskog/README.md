# Discrete Boltzmann transport and Chapman–Enskog certificates

Exact rational checks for discrete velocity moments, BGK collisions, entropy
production and transport coefficients. The repository includes counterexamples
to fourth-order isotropy, population positivity, entropy monotonicity and
binary32 conservation.

## Run

```sh
make check
```

Use Python 3.10 or newer, Make, a C11 compiler with address and undefined
behavior sanitizers and `sha256sum` on Linux. The check runs offline
with one thread. It regenerates the data in a temporary directory, compares
all bytes, checks the manifest, runs the three Python verifiers in each mode
below, then builds and runs the native tests, sanitizers and benchmarks.

```text
python3 -I -B
python3 -I -O -B
python3 -I -B -W error
```

Run `make python-check`, `make verify`, `make sanitize` or `make bench` for
individual stages. To reproduce the corpus separately, run
`python3 -I -B generate.py build/data`. The verifier accepts a directory
argument, for example `python3 -I -B verify.py build/data`.

## Results

| Claim | Exact check |
| --- | --- |
| D1Q3, D2Q9, D3Q19 | All 157 components through order four have zero isotropy residual at $c_s^2=1/3$. |
| Polynomial equilibrium | All 181 coefficients of the mass, momentum and momentum-flux identities agree. The 1,197 grid cases also conserve mass and momentum after relaxation. |
| Binary collisions | Five channel classes conserve particle number, momentum and energy. Of 351 positive states, 288 have strict entropy dissipation and 63 satisfy detailed balance. |
| BGK entropy | All 81 convex relaxation steps toward an entropy minimum satisfy the H inequality. A positive D1Q3 polynomial equilibrium gives a counterexample to a general H theorem. |
| Shear diffusion | A formal series in the spatial derivative gives $\nu=(\tau-1/2)\Delta t/3$. A checkerboard grows for $0<\tau<1/2$ and alternates at constant amplitude at $\tau=1/2$. |
| Monatomic transport | The first Sonine projection gives $\mathrm{Pr}=2/3$. Single-rate thermal BGK gives $1$. The stress projection has zero trace. |
| Knudsen scaling | 39 cases check all four regime labels and both sides of each boundary. |

### Obstructions

* D2Q5 misses all six permutations of the mixed fourth moment. Its
  $xxyy$ component is zero, while isotropy requires $1/9$.
* On D3Q19 at $u=(s,s,s)$ the population along $-e_x$ changes sign at
  $s=1/3$. Axial speed $2/3$ is already supersonic and still gives strictly
  positive populations. The axial rest population becomes negative for
  $|u|^2>2/3$.
* In the [binary32 traces](data/drift.jsonl), sequential mass changes by
  $2^{-23}$ and $-2^{-23}$. The second step starts at an exactly representable
  fixed point and breaks opposite-axis detailed balance. Rational arithmetic
  preserves both mass and momentum in each example.

[Derivations and scope](PROOFS.md) gives the entropy bounds, shear expansion,
first Sonine calculation, regime conventions and limits of each result.
[Data format](FORMAT.md) specifies the grids, field order and float operations.

## Independent checks

* [generate.py](generate.py) and [drift.py](drift.py) produce eight JSONL
  files with 2,008 records and a [SHA-256 manifest](data/SHA256SUMS).
* [verify.py](verify.py) reconstructs the domains, elastic channels and
  moment targets independently. It uses integer nearest-even rounding
  to replay the floating-point traces. [ce_series.py](ce_series.py) and
  [sonine.py](sonine.py) check symbolic identities. The verifiers import
  no generator code.
* [The C engine](native/) constructs separate integer inputs and targets.
  It runs the scalar path and each available AVX2 and AVX-512F path after
  runtime CPU checks. Each path must match every bit of 16 lattice fields
  and 13 rate fields on 43,200 nodes and 43,200 rate cases. Short batches
  exercise all tail lengths. SIMD builds use per-function targets.
* Mutation tests alter data fields, drop and duplicate records, change
  transport and entropy formulas, corrupt native inputs and flip output
  bits. Any surviving mutation fails the check.

The benchmark reports median nanoseconds per node and speedup over the
scalar kernel for each workload. Each of five samples runs 512 calls on
2,048 nodes. The scalar loop sums moments by direction. Both packed paths
use a factored expansion and explicit lane arithmetic. Timings include
these algorithmic differences and depend on the processor and compiler.

Licensed under [Apache-2.0](LICENSE).
