# Exact Bloch bands and SSH edge certificates

A periodic SSH chain has squared band gap $4(v-w)^2$. Cutting the intercell bond makes the distinction between the two gapped phases measurable at the ends. For $w>v$ the edge amplitudes decay as $(-v/w)^{m-1}$. For $v>w$ the same recurrence grows, and an exact factorisation excludes every finite-chain eigenvalue in $(-(v-w),v-w)$.

The finite chain has nonzero determinant for every $v>0$. Its two central levels split by an exponentially small amount in the topological regime. [Derivations](PROOFS.md) give rational bounds on the true splitting, the half-line zero mode and the effect of a staggered potential.

## Reproduce

Run on Linux with Python 3.9 or later, Make and a C11 compiler supporting the flags in the Makefile, including address and undefined behaviour sanitizers. The Python checks use only the standard library.

```sh
make check
```

The command sets `OMP_NUM_THREADS=1`, checks the SHA-256 manifest, regenerates the data in memory and runs the verifiers in three isolated modes. It then tests the sanitized build, the runtime-selected kernel and all available kernels with timings. Any disagreement or surviving injected fault fails the run.

```sh
python3 -I -B bulk_verify.py
python3 -I -O -B edge_verify.py
python3 -I -B -W error drift_verify.py
make bench
make clean
```

Each Python script runs in **all three** modes under `make check`. To update fixtures after a deliberate change, run `make regenerate`, review the diff, then run `make seal` and `make check`. Verification never rewrites the inputs or their hashes.

## What is checked

| Records | Count | Independent calculation |
|---|---:|---|
| [Bulk](data/bulk.jsonl) | 48 SSH, 128 square, 128 honeycomb | Apply hopping stencils to plane waves, square the Hermitian blocks and test chiral symmetry. Check SSH winding by signed edges and ray crossings. |
| [Rings](data/bulk.jsonl) | 24 | Reduce Fourier products at $N=4,8,12,16$ in cyclotomic rings. Compare Bloch moments with real-space traces. |
| [Open chains](data/edge.jsonl) | 36 | Act on both edges at every site, eliminate the open and periodic matrices and check squared-energy bounds at $N=3,4,8,12,16,32$. |
| [Hopping periods](data/edge.jsonl) | 4 | Join two periods, check the seam and sum the half-line norm when the transfer contracts. |
| [Binary32](data/drift.jsonl) | 11 | Reconstruct nearest-even results using rational distances between adjacent bit patterns. |

`generate.py` and the verifiers share no implementation. The 379 JSON lines use reduced fraction strings, integer sizes and integer classifications. A null angular parameter is $k=\pi$. A null winding marks a gap closure. A null bound or pivot vector marks an inapplicable test.

### Where binary32 changes the answer

Each gap example has $w-v=10^{-4}$ and exact squared gap $1/25000000$. At $v=1$ the expanded expression for $E(\pi)^2$ cancels to zero. At $v=2501/2500$ it gives $-2^{-22}$.

For $v=60001/6$ and $w=300005003/30000$, direct rounding merges the hoppings. Rounding each numerator and denominator before division instead yields words `461c40ab` and `461c40aa`. Comparing those values reverses the phase. A single correctly rounded conversion is monotone and cannot reverse the order.

For $v=1/2,\ w=1$ the squared residual is $4^{-N}$. With unit staggering, the edge trial's squared-energy Rayleigh quotient rounds to one already at $N=32$. The squared residual itself rounds to zero at $N=75$ and the amplitude at $N=150$. The records bracket both underflow thresholds.

## Native verification and timings

`native/engine.c` runs scalar, AVX2 and AVX-512F kernels over independent systems. Runtime CPU and operating-system checks select supported paths. `build/verify --auto` uses the highest available instruction set. `--export` writes eleven examples per kernel and backend for `native_verify.py`, which independently checks the rational dispersion, the real-space actions and all Fourier modes on the $5\times3$ torus.

Each backend processes 4,099 systems per kernel and lengths 0 through 17. The SSH lanes carry 12 cells. The square and honeycomb lanes each carry 15 two-sublattice cells. An independent C reference scatters bonds and uses the expanded SSH dispersion. Tests flip every bit of every sampled output, perturb inputs and check untouched tail storage. Python mutations cover the certificate fields, matrix entries, Fourier phases and exported results.

The kernels use signed 64-bit lanes. Products widen signed 32-bit factors to 64 bits. Fixtures restrict hoppings to $1,\ldots,7$, angle integers to magnitude 8191 and lattice amplitudes to magnitude $2^{28}$. [Arithmetic bounds](PROOFS.md#integer-kernels) specify the supported domain.

`make bench` reports median CPU nanoseconds per complete system and the scalar time divided by each SIMD time. Each of nine rounds rotates the execution order and times 512 calls on a warm batch of 256 systems. Automatic vectorisation is disabled for the scalar baseline. Fixture construction, including $\Gamma\psi$, and reference checks are outside the timed loop. Speedups depend on the host and its load.

[Apache License 2.0](LICENSE)
