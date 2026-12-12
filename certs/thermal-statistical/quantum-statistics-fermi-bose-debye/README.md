# Exact certificates for quantum statistics

For $w>1$, the Fermi–Dirac, Maxwell–Boltzmann and Bose–Einstein means obey

$$
0<\frac1{w+1}<\frac1w<\frac1{w-1}.
$$

At $w=1$ the Fermi mean is $1/2$ and the Bose partition sum diverges. The same statistics that change the occupation of one orbital also change its number variance and the number of ways to fill a set of orbitals.

The [proofs](PROOFS.md) give the general arguments for the ordering, fluctuations, Pauli exclusion, Bose pole, Gibbs correction, pressure and heat capacity. The executable checks cover 2,818 rational certificates and an independent grid of 522,753 native cases.

## Reproduce

Run from the repository root on Linux with Python 3.10 or later, Make, a C11 compiler with per-function target attributes, the address and undefined-behaviour sanitizers, libm, diff and sha256sum. No Python packages or network access are needed.

~~~sh
make check
~~~

The build sets `OMP_NUM_THREADS=1`. It checks `SHA256SUMS`, regenerates all seven JSONL files in a temporary directory and compares their bytes. It runs the generator and verifier under all three interpreter modes.

~~~text
python3 -I -B
python3 -I -O -B
python3 -I -B -W error
~~~

The native checks run under ASan and UBSan and again in an optimised build. On x86 the binary uses runtime CPU feature checks and exercises every supported implementation. Other targets use scalar arithmetic. The cold-oscillator probe needs binary32, round-to-nearest ties-to-even, gradual underflow and correctly rounded `expf` at the two test inputs.

| Command | Scope |
| --- | --- |
| `python3 -I -B verify.py --mutate` | Exact data checks and fault injection without a compiler |
| `make python` | Three-mode replay, mutations and binary32 comparison |
| `make native` | Native verification and fault injection |
| `make sanitize` | Both native executables under ASan and UBSan |
| `make bench` | Native verification followed by single-thread timing |
| `make clean` | Remove local builds |

## What the certificates check

[generate.py](generate.py) and [verify.py](verify.py) share no project code. The latter reconstructs the expected domains and checks equations on the supplied fields. Rows use sorted JSON keys, ASCII and LF endings. Counts and indices are integers. Rational fields are reduced strings such as `"3/5"` or `"0"`. Occupation vectors use FD, MB, BE order.

| File in [data](data) | Rows | Independent checks |
| --- | ---: | --- |
| [occupations.jsonl](data/occupations.jsonl) | 1,585 | Both gaps, the half bound and raw moments from Bernoulli, Poisson and geometric laws |
| [boundary.jsonl](data/boundary.jsonl) | 180 | Pauli bound, negative Bose continuation, pole and right-hand divergence |
| [states.jsonl](data/states.jsonl) | 792 | Orbital recurrences, factorial bounds, forbidden counts and signed convolution |
| [gas.jsonl](data/gas.jsonl) | 96 | $PV/U=s/d$, radial integrals and zero-temperature energy and pressure |
| [heat.jsonl](data/heat.jsonl) | 33 | Bernoulli numbers by set partitions, inverse oscillator series and Debye integral through degree 32 |
| [mixing.jsonl](data/mixing.jsonl) | 131 | Raw $4^N$ ratio and bounds on the factorial correction through $N=1024$ |
| [cold.jsonl](data/cold.jsonl) | 1 | Two rational enclosures for the exponential and bounds on the oscillator at $x=90$ |

The Poisson normaliser cancels in the shifted moment sums. The heat-capacity bound for every positive temperature follows from positivity of the reciprocal series. At $x=90$ the direct binary32 evaluation yields NaN. The shifted evaluation gives the positive bit pattern `0x050d2811`, four steps below the correctly rounded `0x050d2815`.

The Python suite alters every scalar field and vector element in every row, then tests framing, schema, ordering and rational encodings. All 33,509 mutations must fail, including those submitted directly to the arithmetic checks after parsing.

## Native grid and arithmetic limits

[engine.c](native/engine.c) constructs its own batches with $1\le q<p\le1023$ and $w=p/q$. The common denominator $D=p(p^2-q^2)$ gives scaled occupations $a,b,c$. The kernels check the cross-products, both gaps and the three variance numerators $a(D-a),bD,c(D+c)$ against scaled second moments. An additional grid $w'=(p-q)/q$ checks the wider Pauli domain, including $w'\le1$.

Each row uses $N=p\bmod16$, $g=1+((q-1)\bmod12)$ and $d=1+((q-1)\bmod64)$. The kernels check the falling and rising products against Pascal counts multiplied by $N!$. They check $g^N$ against exponentiation by squaring. They also check $(d+2)\bar\varepsilon_0=d\varepsilon_F$ in integer energy units.

[simd.h](native/simd.h) instantiates four-lane AVX2 and eight-lane AVX-512F kernels with scalar tails. The following bounds apply to the internal grid and its prescribed faults.

* $D<2^{30}$, $a\le D$ and $b,c<2^{31}$. Variance factors fit 32 bits and the second-moment sums are below $10\cdot2^{60}<2^{64}$. Energy factors fit 32 bits as well.
* The largest rising product is $26!/11!=10{,}103{,}301{,}395{,}066{,}880{,}000$. It exceeds the signed 64-bit range. Splitting each accumulator into two 32-bit halves gives exact unsigned products with the small factors using AVX-512F alone or AVX2.

The verifier compares all eight output words per row, including error masks, against scalar results. A second pass rotates 17 faults through the lanes, with 491,954 altered rows and 30,799 controls. Each altered row must produce its specified mask. The separate [binary32 probe](native/heat.c) also rejects six zeroed observations.

The benchmark reports median nanoseconds per row and scalar-relative speedup over nine samples per implementation. Each sample traverses 16 precomputed batches 128 times, or 2,077,696 rows. Backend order rotates. The timed interval excludes input construction and includes a checksum of changing output lanes. Results depend on CPU frequency, load and compiler.

## Licence

[Apache-2.0](LICENSE)
