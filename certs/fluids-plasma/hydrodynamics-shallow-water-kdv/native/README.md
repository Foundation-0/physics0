# Native verification

The C11 executable generates its own 65,539 paired rows from a fixed unsigned
xorshift sequence and explicit boundary cases. It needs no files at runtime.
On x86 the CPU feature tests select the available kernels. The verifier runs
all of them, including scalar. The two SIMD variants instantiate the same
vector formulas at widths four and eight. Each uses a scalar tail.

## Thirteen signed 64-bit outputs per row

For integer depths $a<b$ and scale $1\le s\le4$, take
$q=sab(a+b)$ and $g=2sq$. The jump kernel returns

* $B=2q^2-gab(a+b)$,
* $q^2-ga^3$ and $gb^3-q^2$,
* $(b-a)^3$,
* $4ga^2b^2[E_1-E_2-(b-a)^3/(4ab)]$.

The first and last entries must vanish. The other three must be positive.
The reference computes the momentum-flux difference scaled by $2ab$,
which equals $(b-a)B$, evaluates the factored Froude margins and uses
$(b^2-a^2)B$ for the last entry. Equal depths only occur in fault tests.

The wave kernel returns both integers of the unreduced interaction ratio
$(k-l)^2/(k+l)^2$, the amplitudes and speeds of the two waves, and both
sides of the Miura identity for $u=v^2+v_x$,

$$
u_t-6uu_x+u_{xxx}=(2v+\partial_x)(v_t-6v^2v_x+v_{xxx}).
$$

The verifier checks $k>l>0$ via the speeds, the open unit interval for
the ratio and the amplitude and dispersion locks $c=2A$, $kc=4k^3$.
Even rows impose mKdV and its spatial derivative. Odd rows have independent
time jets, so both sides can be large and nonzero. The reference evaluates
the expanded common polynomial.

## Arithmetic bounds

Inputs pass range checks before evaluation. Each vector multiply takes
signed 32-bit factors from the low halves of 64-bit lanes and produces
a full 64-bit product. This requires no extension beyond AVX2 or AVX-512F
respectively.

* $1\le a,b\le64$, $1\le q\le2^{21}$, $1\le g\le2^{24}$.
  The head kernel groups factors as $q(b\pm a)$, $g(b-a)$,
  $4a^2b^2$ and $ab(b-a)^2$. All vector factors have magnitude below
  $2^{30}$. All jump intermediates have magnitude below $2^{58}$.
* $1\le k,l\le2^{20}$, so sums and doubles are at most $2^{21}$.
  The largest dispersion product is $4k^3\le 2^{62}$.
* The absolute values of $v$ through $v_{xxxx}$ are at most 256,
  with $|v_t|\le2^{27}$, $|v_{tx}|\le2^{29}$.
  The mKdV residual and its derivative have magnitude below $2^{28}$
  and $2^{30}$. All jet products and sums fit below $2^{38}$ in
  magnitude.

## Checks and timings

Byte comparisons cover every field, unaligned starts and all tail lengths.
Guard words surround the short test ranges. Fault tests alter each input
bound, break physical constraints within bounds, and flip each bit of each
output field in both a full vector and a tail row.

Run `make bench` from the project root for separate jump and wave timings.
Each result is the median of seven CPU-time trials over 4,096 calls on
the same 1,024-row block. A volatile function pointer preserves the calls.
The timings include loads and stores, exclude generation and validation,
and use the scalar median as the speedup baseline. These are cache-resident
microbenchmarks.
