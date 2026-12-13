# Integer verifier

Each of the 1,031 rows in a batch carries four independent problems. The
generator in `main.c` builds seven batches for steps 0 through 6. It uses a
fixed unsigned 32-bit xorshift sequence and reads no Python data. The
reference computes matrix entries by contraction, propagates variance one
step at a time, constructs cycles from conductances and contracts a graph
Laplacian against the potentials. The scalar and SIMD kernels return seven
signed 64-bit values and a flag word per row. Every bit is compared.

| Output | Identity or test |
| --- | --- |
| `R00 R01 R11` | Independent entries of the symmetric residual $A S + S A^T - 2D$. The three diffusion inputs hold $2D$. |
| `NOISE` | $(b^2-a^2)V_\infty - Q$, with $\alpha=a/b$ and innovation variance $Q/b^2$. |
| `RELAX` | $b^{2n} V_\infty + a^{2n}(V_0-V_\infty)-N$, with proposed variance $N/b^{2n}$. |
| `CYCLE` | Forward product minus reverse product on a triangle. |
| `ENERGY` | $\sum_j w_j (u_j-u_{j+1})^2$ with indices modulo three. |
| `FLAGS` | Bits 0 through 3 mark a nonzero matrix, noise, relaxation or cycle residual. Bit 4 marks negative energy. |

The variance reference starts at $N_0=V_0$ and computes
$N_{j+1}=a^2N_j+b^{2j}Q$ with the stationary noise numerator. The noise
check separately catches an inconsistent supplied $Q$. Reversible triangles
have forward and reverse rates $c_j m_j$ and $c_j m_{j+1}$ on edge $j$,
so $\pi_j$ is proportional to $1/m_j$. A separate symmetric triangle tests
a difference of exactly $3\cdot 2^{32}$ between the products after one
directed rate increases by 12. Driven triangles must set the cycle flag.
The Dirichlet weights stay positive and independent of the drive.

## Exact arithmetic domain

The kernels accept only the internally generated, bounded arrays. Both
vector widths use signed 32-by-32 multiplication into 64-bit lanes.
All additions, subtractions, sign tests and comparisons use full
64-bit lanes. The following bounds include injected faults.

* Before perturbation, $A$ has diagonal entries in $[60000,90000]$ and
  off-diagonal magnitudes at most 10000. The symmetric $S$ has diagonal
  entries in $[50000,90000]$ and off-diagonal magnitude at most 5000.
  Thus $S$ and the symmetric part of $A$ are positive definite. The
  diagonal of $2D$ is at least $5.9\cdot10^9$ and the off-diagonal
  magnitude at most $2.7\cdot10^9$, ensuring positive diffusion.
  A unit perturbation of $A$ or $S$ keeps every product operand below
  180003 in magnitude. The largest injected change to $2D$ is $2^{40}$.
* $|a|<b\le5$ and $0\le n\le6$ give $b^{2n}\le244140625$.
  Both initial and stationary variances lie in $[0,2^{22}]$.
  The recurrence stays between them after division by $b^{2n}$.
  Hence the unperturbed numerator is below $2^{50}$ and even the
  closed-form intermediate sums and $2^{40}$ faults remain below $2^{52}$
  in magnitude.
* A rate is at most 40012, so even the product of two rates is below
  $2^{31}$. A triple product is below $2^{46}$. A potential difference
  has magnitude at most 40000, so its square fits in 31 magnitude bits.
  Weights have magnitude at most 2000001. The three-term sum and the
  intermediate flux contraction both have magnitude below $2^{55}$.

## Faults and timing

`make native` and `make sanitize` check every available backend. The CPU
feature checks gate the four-lane AVX2 and eight-lane AVX-512F functions.
Both use unaligned accesses and pass any remaining rows to the scalar
kernel. Sixteen additional ranges test all tail lengths, a nonzero start
and unchanged guard words. The fault suite changes each of the 28 input
fields in turn and negates all three weights in a separate test. Each
of those 29 batches has 1,031 rows. Perturbing positive weights or
potentials can preserve positivity, so the verifier also requires the
energy to change and match the independently recomputed value. Finally
it flips every bit position of each output field to test the comparator.

`make bench` runs verification first. Each timed call processes the same
six-step batch, including stores and the scalar tail. The benchmark
rotates backend order, warms each kernel and measures process CPU time for
2,048 calls per sample. It validates the output after each sample. The
reported speedup divides the median scalar time by the corresponding
backend median over nine samples. Automatic loop vectorisation is disabled.
