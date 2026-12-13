# Exact Ising certificates

This repository checks a fixed set of finite statistical mechanics calculations twice.
The Python and C11 verifiers independently reconstruct [86 records](corpus/certificates.txt).
Each computes exact coefficients or rational witnesses, checks the underlying identities,
and compares every byte with the file. A successful run prints one SHA-256 digest.

| Records | What the checks establish |
| --- | --- |
| 4 transfer matrices, 1 open chain, 14 rings, 6 tori | The transfer trace equals the full spin sum on rings of length 3 through 16 and periodic lattices of sizes 2×2, 2×3, 2×4, 3×3, 3×4 and 4×4. The largest torus has 65,536 configurations. |
| 6 dual pairs and 1 fixed point | Dual domain walls cover each even edge subset twice. Both torus sizes require four twist sectors. The decreasing duality map fixes $\sqrt{2}-1$. |
| 7 random-cluster graphs | For each of 2, 3 and 4 colors the full Potts spin and bond polynomials agree. Evaluation at $v=-1$ gives the number of proper colorings. |
| 42 Lee–Yang cases | All 192 roots across 40 ferromagnetic cases are simple and on the unit circle. Each of two antiferromagnetic controls has exactly two roots off it. |
| 5 driving protocols | All 426 forward and reverse path pairs for the four balanced protocols satisfy Crooks and give zero Jarzynski residual. The eight-path control has residual $1/12$. A cyclic two-state protocol gives a strict Landauer bound for a partial reset. |

The [mathematical notes and record format](docs/certificates.md) derive the normalization,
explain finite-ring correlations, and distinguish the self-dual point from a proof of a
thermodynamic singularity. The root counts and path results apply to the specified instances.

## Run the checks

The verifiers require only the Python 3 standard library or a C11 compiler with signed
`__int128` and checked arithmetic builtins. The full suite uses Linux, Python with
`int.bit_count`, GCC with AddressSanitizer and UndefinedBehaviorSanitizer, GNU Make,
Git and coreutils. No packages or data downloads are needed.

```sh
make verify
make check
make benchmark
```

`make verify` compares the full output of each command with the SHA-256 of the corpus.
The expected digest is `8143fb23419d44cd24af58148b7bd8c8b4af0c8a73ccd29a3973c631f93a0c1c`.

```sh
python3 -I -B python/verify.py corpus/certificates.txt
python3 -I -O -B python/verify.py corpus/certificates.txt
python3 -I -B -W error python/verify.py corpus/certificates.txt
python3 -I -O -B -W error python/verify.py corpus/certificates.txt
.build/verify corpus/certificates.txt
.build/verify-san corpus/certificates.txt
```

For C alone, `make .build/verify` builds the optimized executable. It needs only
the corpus at runtime. The two implementations share the record specification and
test cases. Each has its own graph constructions, algorithms and arithmetic.
For example, Python uses sparse propagation for the transfer trace and rational
long division for Sturm sequences. C uses polynomial matrix squaring and signed
integer remainders with positive rescaling. The C executable includes SHA-256.

## Audit and measurements

`make check` runs verification, 52 consistency checks, 39 boundary checks, a mutation
audit, source checks and `sha256sum -c SHA256SUMS`. The manifest covers every other tracked file.
The consistency checks recover cut polynomials from the random-cluster expansion,
compare each untwisted sector with its dual spin sum, and specialize all 40
ferromagnetic fugacity polynomials at zero field. The boundary cases include signed 128-bit limits, rational cancellation, SHA-256
padding boundaries and repeated roots.

The [mutation suite](tests/mutate.py) defines 68 distinct changes. Each of 32
damaged inputs runs against optimized Python and both C binaries. Another 18 changes
per language alter the computation or a guard, with each C change tested in both
builds. All 150 executions must exhibit the specific predicted behavior. For
example, dropping the final input check must let an appended byte through, which
the original verifier rejects. A compiler failure, crash, unexpected diagnostic
or sanitizer report fails the audit. The kill rate describes this finite catalog.

`make benchmark` warms up each executable once, then alternates three full process
runs per verifier. It reports integer nanoseconds, the ratio of median wall times
and the largest measured resident set per verifier. The Linux measurement helper
uses a monotonic clock and `wait4`. Verification and benchmarking enforce a strict
250 MiB peak RSS limit with `OMP_NUM_THREADS=1` and `CUDA_VISIBLE_DEVICES=""`.

To review a regenerated corpus without changing the tracked copy, run

```sh
python3 -I -B python/verify.py --emit | cmp - corpus/certificates.txt
```

`make regen` replaces the corpus. After reviewing any changes and staging new paths,
use `make manifest` to update the checksums. `make clean` removes the build directory.

## Scope and license

`WEIGHTS=0`

Law-4 novelty tag — N0 statistical mechanics, N1 engineering candidate for independent cross-language exact certification.

[MIT](LICENSE) © 2026 Foundation-0 Contributors.
