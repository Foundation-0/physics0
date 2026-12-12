# Ising transfer matrices and the Onsager critical point

This repository checks Ising partition functions, correlations and duality
with integers, rational numbers and polynomials. The mathematical verifier
uses no transcendental functions. The native verifier compares complete
64-bit output arrays and separately demonstrates a binary32 overflow.

## Reproduce the checks

Use Python 3.10 or later, Make, `sha256sum` and a C11 compiler with target
attributes, x86 intrinsics and address and undefined-behavior sanitizers.
The overflow test requires IEEE binary32 with default rounding. Python uses
only the standard library.

```sh
make check
make bench
```

`make check` sets `OMP_NUM_THREADS=1`. It runs Python in isolated mode,
with optimization and with warnings promoted to errors. It builds strict
C11 and ASan/UBSan variants, tests mutations, compares 58 native histogram
rows with Python and checks [SHA256SUMS](SHA256SUMS). Verification reads
the committed data. Use `make data` to regenerate it.

## Exact coverage

| Calculation | Domain | Result checked |
|---|---|---|
| Ring partition function | $N=2,\ldots,16$ | 131,068 spin assignments, 402 joint Laurent terms, 180 rational traces |
| Zero-field correlations | Path and ring, every $0\le r<N$ | 1,080 expectations from enumeration, spin insertions and eigenvalues |
| Square strips | $2\times2,2\times3,3\times3,3\times4,4\times4$, open and periodic | 140,448 assignments, 98 nonzero Laurent coefficients |
| High and low temperature | Five fixed-exterior duals and five tori | 141,046 matching edge masks in 25 sectors |
| Lee–Yang zeros | Paths and rings of 1–12 sites, both boundaries on $2\times2$ and $2\times3$ | All 176 zeros on 28 graphs have modulus one for every real $x>1$ |

The chain verifier compares coefficients for arbitrary $x=e^{\beta J}>1$
and $y=e^{\beta h}>0$. It also evaluates the matrix at
$x\in\{5/4,3/2,2,3\}$ and $y\in\{2/3,1,5/3\}$.
Periodic directions of length two have two parallel bonds. The one-site
ring in the field test has one constant self-interaction.

Three independent implementations compute each strip polynomial.
[Spin enumeration](certs/spins.py) visits every assignment.
[Column transfer](certs/transfer.py) contracts a symmetric matrix of
dimension $2^L$. The [van der Waerden expansion](certs/loops.py) enumerates
the cycle space and converts it to Laurent coefficients. These modules
share no graph builder, energy routine or polynomial operations.

[Dual face spins](certs/walls.py) recover the same closed edge sets at
$e^{-2K^*}=\tanh K$. On a torus the identity requires all four combinations
of periodic and antiperiodic seams. The untwisted sector alone misses
loops with nonzero winding parity. The [quadratic-field check](certs/duality.py)
verifies $v_c=\sqrt 2-1$, $e^{2K_c}=1+\sqrt 2$ and $\sinh(2K_c)=1$.
[Derivations and scope](PROOFS.md) give the normalizations, the symbolic
Sturm argument and the distinction between a finite duality identity and
the infinite-volume critical point.

## Obstructions

- **Finite-temperature chain.** The spectral gap is $2/x>0$.
  The ratio $(x^2-1)/(x^2+1)$ lies strictly between zero and one.
  The analytic pressure has zero field derivative at $y=1$ after taking
  the volume limit. The correlation length is finite.
- **Antiferromagnetic bonds.** At $J=-1$ the triangle satisfies at most
  two of three bonds. Six of eight states attain energy $-1$, giving
  ground-state entropy $k_B\log 6$ for this plaquette. The square has
  two alternating ground states of energy $-4$ and satisfies all four bonds.
- **Overflow.** At $N=100$, $x=3$, binary32 gives positive infinity for
  both the partition sum and the nearest-neighbor numerator. Division
  produces NaN. Scaling by $\lambda_+^{100}$ gives the exact finite ratio
  $((4/5)+(4/5)^{99})/(1+(4/5)^{100})$.

## Native verification and timing

Runtime CPU checks enable each supported engine. Scalar, AVX2 and AVX-512F
use one, four and eight 64-bit lanes. Independent scalar oracles check each
lane before any benchmark. The build disables automatic vectorization and
uses per-function targets.

- On the $3\times4$ and $4\times4$ tori the kernels compute energy and
  magnetization for 69,632 states. Given all horizontal bonds and one
  vertical seam, parity forces the next three rows. Checking the final row
  leaves 139,264 even subgraphs among 1,081,344 candidates.
- For $x=p/q$, multiplying the zero-field matrix by $pq$ gives entries
  $p^2,q^2$. The batch includes all $1\le q<p\le31$, $2\le N\le16$,
  $0\le r\le N$ with $2(p^2+q^2)^N\le 2^{63}-1$. The 14,502 tuples
  include unreduced ratios and exclude padding. The verifier checks
  eigenvalues, correlation numerators and denominators, and the cleared
  Kramers–Wannier product identity.
- With all engines enabled, the tests detect 45 Python and 44 native
  runtime corruptions. [Source mutation tests](mutate.py) also change
  eight Python and six C formulas or stores in disposable copies. Each
  must fail at its expected check.
- `make bench` reports median process time per complete kernel sweep and
  speedup over scalar. It interleaves seven samples per engine, calibrating
  each batch to at least 20 ms. Timings depend on hardware and load.

## Data

The five [JSONL files](data/) hold 228 records. Rational strings are reduced.
Dense arrays use increasing powers or distances. In `strip.jsonl`, Laurent
keys are signed exponents and the two sector bits give horizontal then
vertical winding. In `lee_yang.jsonl`, outer indices are powers of $z$ or
$w$, inner indices are powers of $t=x^2-1$. Each Sturm row records
`[degree, coefficient sum]` for the leading coefficient and the two
sign-adjusted endpoint values. Verification reconstructs the full polynomials.

Licensed under [Apache-2.0](LICENSE).
