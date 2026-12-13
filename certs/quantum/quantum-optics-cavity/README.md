# Quantum optics and cavity certificates

A balanced beam splitter sends two identical photons to the same port with
probability one. Rotate one polarization by a quarter turn and the coincidence
probability becomes exactly 1/2. Both experiments fit in two lines of
[the certificate file](data/records.txt).

```text
hom 1/2 1 1/2 0 1/2 1/2 0 1/2 1
hom 1/2 0 1/2 0 1/2 1/4 1/2 1/4 1
```

The first two numbers give power reflectivity and squared photon overlap.
The final four give P(2,0), P(1,1), P(0,2) and ideal visibility. Keeping
squared amplitudes rational avoids approximating 1/√2.

Two independent implementations check all 303 records. Python uses integers,
`Fraction` and integer square roots. C11 parses the same bytes and recomputes
each claim with checked integer arithmetic. A separate C library propagates
batches of optical modes and cavity rays with a common exact denominator.

## Reproduce

Use a Linux environment with Python 3.10 or newer, a C11 compiler with address
and undefined-behavior sanitizers, Make and the standard checksum utilities.
The tests run offline with the Python standard library. The build sets
`OMP_NUM_THREADS=1` and `WEIGHTS=0`.

```sh
make check     # rebuild, verify, compare three Python modes, sanitize and check hashes
make bench     # single-thread benchmark of the supported instruction sets
make clean     # remove generated files
```

For a shorter run, `make verify` checks the ordered corpus, regenerates it
under `build/` for a byte comparison and runs the C checker. Both stream
interfaces accept individual records or a nonempty collection in any order.

```sh
make verify
printf '%s\n' 'squeeze 2 5/4 3/4 1 1/16 1 0 1/16' | python3 -I -B verify.py --stream
printf '%s\n' 'squeeze 2 5/4 3/4 1 1/16 1 0 1/16' | build/check
```

## Exact results

| Family | Rows | Example checked in both implementations |
| --- | ---: | --- |
| Splitter and Mach–Zehnder | 63 | Amplitudes 3/5 and 4/5, phase i. Output powers 337/625 and 288/625 |
| Hong–Ou–Mandel | 30 | At reflectivity 9/25, identical photons give coincidence 49/625 and visibility 288/337 |
| Two-mirror cavity | 48 | 16 interior, 20 boundary and 12 unstable maps. Every determinant is 1 |
| Jaynes–Cummings | 40 | At g = 1, n = 3 and detuning 3, the squared splitting is 25. With κ = 5, γ = 1, C = 1/5 and the pole gap is at threshold |
| Airy transmission | 27 | At R = 9/10 the peak is 1 and the half-power point is sin²(φ/2) = 1/360 |
| Fock ladder | 72 | Cutoff N = 7 gives diagonal commutator entries 1 through state 6 and −7 at state 7 |
| Squeezing | 15 | At s = 2 the variances are 1/16 and 1. Their product is 1/16 |
| Rounding drift | 8 | Four stable geometries acquire an expanding eigenvalue in both binary32 and bf16 |

For a two-mirror cavity, the inclusive test 0 ≤ g₁g₂ ≤ 1 is equivalent to
|A + D| ≤ 2. Equality needs care. A confocal map of −I stays bounded,
whereas a planar shear can grow linearly. Outside the interval, the record
gives a lower bound on the spectral radius. One example has trace 14 and
spectral radius greater than 7.

The drift cases use power reflectivity 9999/10000 and unit mirror separation.
For curvatures 9227/4000 and 8851/5014, rounding each operation to nearest
with ties to even changes the ray map as follows.

| Arithmetic | Trace | Determinant of stored matrix | Characteristic polynomial at 1 |
| --- | ---: | ---: | ---: |
| Exact | 10027999/5014000 | 1 | 1/5014000 |
| binary32 | 8388609/4194304 | 4398041245791/4398046511104 | −6313889/4398046511104 |
| bf16 | 65/32 | 457/512 | −71/512 |

A negative polynomial value at 1 proves a real eigenvalue above 1, even
after the unit-determinant hypothesis fails. The determinant measures
oriented ray area. Mirror reflectivity controls the Airy response separately.
These examples make no claim about optical energy gain.

[Record layout and derivations](docs/records.md) give the conventions,
input bounds, failure witnesses and scope of the strong-coupling test.

## Native propagation

The [C API](csrc/kernel.h) accepts mode-major signed 64-bit arrays. A layer
acts on disjoint adjacent pairs by the rotation `[[p,q],[-q,p]] / d`.
Rectangular Clements and triangular Reck schedules use the same interface.
Idle modes are rescaled at each layer. Complex fields can use separate
real and imaginary slots, as in the [Mach–Zehnder test](tests/test_kernel.py).
The library executes supplied schedules and does not synthesize a mesh
from a target unitary.

The output scale is the product of the stage denominators. Divide the output
integers by this scale and by the input denominator. There is no division
or rounding between stages. The mesh preserves squared norm. An ABCD map
preserves oriented area and the quadratic form det(v, Mv).

A conservative row-sum bound checks every intermediate and the scale before
any write. The supported numerator range is ±(2⁶³ − 1). Cancellation can
make a rejected calculation fit in hindsight. Unsupported instruction sets,
invalid maps and range failures leave the buffers unchanged. The scalar path
works without vector extensions. On x86, compilers with target intrinsics
can also build AVX2 and AVX-512F in the same binary.

### Measured performance

One single-core x86-64 run, in millions of active 2×2 transformations per
second. Each row reports the median CPU time of seven trials of 512 calls.
Timing includes input restoration and overflow checks. Every trial compares
the final buffer and scale with the scalar result.

| Path | Mesh | Speedup | Cavity | Speedup |
| --- | ---: | ---: | ---: | ---: |
| Scalar | 864.34 | 1.00× | 975.42 | 1.00× |
| AVX2 | 2684.68 | 3.11× | 3791.46 | 3.89× |
| AVX-512F | 3156.67 | 3.65× | 4104.02 | 4.21× |

The mesh has 16 modes, 256 samples and 90 active pairs in 12 layers.
The cavity propagates 2048 rays for 16 trips. Timings vary by system.

## Verification coverage

- 34 Python test methods and 3,961 native checks on the four dispatch paths.
  Every Python file runs with `-I -B`, `-I -O -B` and `-I -B -W error`.
  The three runs must produce identical standard output.
- Per path, 205 meshes and 447 cavity cases cover 2–17 modes, vector tails,
  signed wide products and up to 65,536 trips. Automatic dispatch, scalar,
  AVX2 and AVX-512F matched the rational oracle on 99,716 integer outputs
  and 2,608 scales combined, with zero differing bits.
- The [mutation suite](tests/test_mutations.py) caught 157 of 157 single-site
  changes to the Python formulas and boundary conditions.
- Both checkers rejected all 4,945 distinct [corruptions](tests/test_corruptions.py),
  including 2,649 altered results, 2,283 malformed lines and 13 coordinated
  forgeries. Valid controls accompany the negative cases.

`SHA256SUMS` covers every tracked file except itself. In a checkout,
`make checksums` also compares the manifest's filenames with the index.
The manifest detects changes relative to a trusted copy.

Licensed under [Apache-2.0](LICENSE).
