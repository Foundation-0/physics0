# Fluid vortex certificates

Reproduce a three-vortex collapse, split a periodic velocity field into orthogonal
components, and recover lift from pressure using exact rational arithmetic. The
Python reference uses integers and fractions. Independent C11 kernels compute
flux, circulation and Biot–Savart terms with scalar, AVX2 and AVX-512F paths.

## Run

Use Python 3.10 or later. The native build targets Linux with Make and a C11
compiler supporting `-fno-tree-vectorize`. No package installation or network
access is needed.

```sh
make hashes
make verify
make check
make bench
```

`make verify` replays the [50 records](data/certificates.jsonl) in Python.
`make check` builds both the dispatching and scalar-only libraries, then runs
the replay, native comparisons, unit tests and adversarial suites under
`python3 -I -B`, `python3 -I -O -B` and `python3 -I -B -W error`.
Make sets `OMP_NUM_THREADS=1`. Run `make clean` to remove build products.

## Results

| Family | Records | Exact witnesses |
|---|---:|---|
| Point vortices | 10 | A triangle with circulations $(3,5,-15/8)$ collapses at $t/(2\pi)=8584/105$. Its mirror expands. |
| Thomson rings | 16 | For unit strength and radius the largest nontrivial squared growth rates at $N=6,7,8$ are $-9/4,0,8$. |
| Periodic MAC grids | 6 | A wrapped loop gives circulation and summed curl $-7/5$ before and after projection. All three component inner products vanish. |
| Cylinder flow | 4 | At radius 2, speed 3, density 7 and $\Gamma/(2\pi)=5$, the pressure force divided by $2\pi$ is $(0,-105)$. |
| Poiseuille flow | 6 | With unit radius or half-gap and pressure drive 2, signed wall shear is $-2$ in the channel and $-1$ in the pipe. |
| Rayleigh criterion | 8 | $U=y-y^3$ has a simple curvature zero at 0. The double zero of $U=y^4$ leaves curvature one-signed. |

Individual distances generally change. The vortex checks include their rates,
the conserved weighted sum of their squares and the logarithmic Hamiltonian.
Ring stability refers to the linearized spectrum in a rotating frame.
The heptagon has a degenerate zero mode. An inflection point alone gives no
conclusion about growth. [Derivations and conventions](docs/mathematics.md)
give the formulas, hypotheses and limits of each check.

### Where binary64 fails

All three examples start with exactly representable numbers. The comparison
uses the stated operation order and records the rounded answer as a fraction.

| Quantity | Exact | Binary64 |
|---|---:|---:|
| First impulse component, adding $2^{53},1,-2^{53}$ | 1 | 0 |
| Weighted squared-distance sum near collapse | −15 | +128 |
| Maximum absolute divergence after a 2×2 pressure solve | 0 | 1/2 |

## Verification

The 50 unit tests include a compressible field, a fake split with inner product
−2, isolated failures of the two collapse conditions, a collinear triple and
the growing fourth mode of an octagon. Native tests compare every output byte
on 73 grid shapes and 39 source counts, including tails, periodic seams and
signed integer extremes. They also aggregate the C terms as fractions and
check that the C verifiers detect single-bit changes.

| Adversarial suite | Result |
|---|---:|
| Arithmetic operators changed individually in the Python source | 187 / 187 killed |
| Distinct corrupt records, including 1,196 single-value edits | 1,724 / 1,724 rejected |

`make adversarial` runs both suites. A mutant must change a replayed answer
or fail a mathematical check. Compilation errors fail the suite. The counts
describe these specific edits.

Each JSON line has `kind`, `input` and `result`. Use integers for whole values
and reduced strings such as `"-15/8"` for other rationals. Keys are sorted,
with compact ASCII encoding and one final newline. Replay checks the exact
encoding, all results and the order and completeness of the input cases.
Use `python3 -I -B certificates.py --file copy.jsonl` to check a copy.
`make records` rebuilds the corpus. After staging intentional changes, run
`make sums` to hash all tracked files except the manifest itself.

## Native kernels and timing

The [C interface](csrc/fluid.h) takes contiguous signed 32-bit inputs and writes
64-bit results. Runtime dispatch selects the widest supported path on x86.
Other targets use scalar code. Explicit SIMD intrinsics remain enabled while
automatic vectorization is disabled for the scalar comparison.

One single-threaded run gave the following medians. The grid has 257×127 cells
and the interaction batch has 32,771 sources for one target.

| Kernel | Path | ns/item | vs Python | vs scalar C |
|---|---|---:|---:|---:|
| Divergence and curl | Scalar | 1.278 | 336.84× | 1.00× |
| | AVX2 | 0.819 | 525.31× | 1.56× |
| | AVX-512F | 0.882 | 487.71× | 1.45× |
| Biot–Savart pairs | Scalar | 1.784 | 171.95× | 1.00× |
| | AVX2 | 0.984 | 311.68× | 1.81× |
| | AVX-512F | 1.101 | 278.56× | 1.62× |

Each median covers nine batches of one Python call or 300 C calls. Python
builds output lists. C reuses arrays and the timer includes the binding call.
Input preparation, verification and rational reduction are outside the timer.
Peak benchmark RSS was 34.07 MiB. Timings depend on the machine and load.

[MIT license](LICENSE)
