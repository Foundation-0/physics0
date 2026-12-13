# Quantum channel certificates

Verify quantum channels and entanglement witnesses with exact arithmetic.
The Python library uses integers and pairs of `Fraction` values for
$\mathbb{Q}(i)$. An independent C11 program checks integer-scaled channel
certificates. Separate scalar, AVX2 and AVX-512F kernels process batches of
fixed-point matrices.

## Reproduce the results

Use Python 3.10 or newer, a C11 compiler, Make and `sha256sum` on Linux.
No Python packages, downloads or accelerators are required. Run from the
repository root.

```sh
make checksums
make verify       # Replay 37 records and check 8 channels independently in C
make parity       # All tests in three isolated Python modes
make bench        # Measure all available kernel paths
```

`make test` runs one pass. `make scalar` checks a build with SIMD disabled.
`make sanitize` runs the C self-test and certificate checker with address
and undefined-behavior instrumentation on supported compilers. The Makefile
sets `OMP_NUM_THREADS=1` and `WEIGHTS=0`. The C code is single-threaded.

To inspect a certificate or supply a different square Kraus list, use the
library directly.

```sh
python3 -I -B - <<'PY'
import sys
from fractions import Fraction as F
sys.path.insert(0, "src")
from qcert.channels import certify
from qcert.states import werner

channel = certify([[[1, 0], [0, F(4, 5)]], [[0, F(3, 5)], [0, 0]]])
print(channel["factor"]["d"])          # 1, 0, 9/25, 0
print(werner(F(1, 2))["expectation"])  # -1/8
PY
```

## Channel certificates

The Choi matrix uses input-first order and no normalization factor.
For each matrix unit $E_{ij}$ the verifier compares a direct formula,
the Kraus sum and the reduced dilation $\operatorname{Tr}_E(VE_{ij}V^\dagger)$.
These 37 basis tests establish equality on every input by linearity.
All residuals are zero. The verifier also checks
$\sum_k K_k^\dagger K_k=V^\dagger V=\operatorname{Tr}_B J=I$
and reconstructs $J=LDL^\dagger$. It accepts a zero pivot only when the
entire remaining column of the Schur complement vanishes.

| Channel | Parameter or action on A | Kraus count | Choi rank | Squared trace distance after |
|---|---|---:|---:|---:|
| Depolarizing | $A/2+\operatorname{Tr}(A)I/4$ | 5 | 4 | 61/1600 |
| Dephasing | Keep the diagonal | 2 | 2 | 1/16 |
| Bit flip | 9/25 | 2 | 2 | 2989/250000 |
| Phase flip | 16/25 | 2 | 2 | 17389/250000 |
| Amplitude damping | 9/25 | 2 | 2 | 52/625 |
| Werner–Holevo | $(\operatorname{Tr}(A)I-A^\top)/2$ in dimension 3 | 3 | 3 | 61/3600 |
| Unital Pauli | $(1,4,16,100)/121$ for $I,X,Y,Z$ | 4 | 4 | 436509/5856400 |
| Phase gate | Conjugate by $\operatorname{diag}(1,i)$ | 1 | 1 | 61/400 |

[Channel conventions](https://cs.uwaterloo.ca/~watrous/TQI/TQI.2.pdf)
also fix the transpose obstruction. Transposition preserves positivity
because it conjugates a Hermitian matrix and its Gram factors. All six
density probes pass. Its Choi matrix is SWAP, which sends
$v=(0,1,-1,0)^\top$ to $-v$. Thus $v^\dagger Jv=-2$ and the map fails
complete positivity. Removing the second damping operator loses trace
$9/25$ on the excited state. A separate trace-one input fails Hermiticity.

### Data processing

The table uses noncommuting full-rank pairs with initial squared trace
distance $61/400$ for qubits and $61/900$ for the qutrit. Their differences
are traceless and confined to a two-dimensional block, so the squared
distance is $\operatorname{Tr}((\rho-\sigma)^2)/2$.

Both trace distance and [quantum relative entropy](https://cs.uwaterloo.ca/~watrous/TQI/TQI.5.pdf)
decrease strictly in seven cases. The phase gate preserves both. For
spectral resolutions $\rho=\sum_i p_i P_i$ and $\sigma=\sum_j q_j Q_j$,
each entropy term is $p_i\operatorname{Tr}(P_iQ_j)\log(p_i/q_j)$.
The verifier checks the projectors and clears the coefficient denominators
in the input minus output difference. Exponentiation reduces its sign to a
rational product compared with one. No numerical logarithms are evaluated.
These checks cover the recorded pairs with rational spectra. They do not
implement a general entropy solver.

## Entanglement and cloning

* **Werner states.** Let $P_-$ project onto the normalized singlet.
  For $pP_-+(1-p)I/4$ the partial transpose has three eigenvalues $(1+p)/4$ and one
  $(1-3p)/4$. A fixed orthogonal basis verifies all four equations.
  The [two-qubit PPT threshold](https://arxiv.org/abs/quant-ph/9605038)
  is $1/3$. The code also constructs separable mixtures throughout
  $-1/3\le p\le1/3$ by interpolating the correlated and anticorrelated
  products along the three Pauli axes. The witness $W=Q^{T_B}$ uses the
  normalized projector $Q$ onto $(1,0,0,1)$. Its expectation on $x\otimes y$
  equals that of $Q$ on $x\otimes\bar y$, hence is nonnegative on every
  separable state. On the Werner family it is $(1-3p)/4$.
* **PPT entanglement in dimension 3 × 3.** The
  [Horodecki state](https://arxiv.org/abs/quant-ph/9703004) at $a=3/5$
  has rational entries because $\sqrt{1-a^2}=4/5$. The pivots of
  $29\rho$ are $(3,3,3,3,0,3,4,3,0)$ and those of $29\rho^{T_B}$ are
  $(3,3,3,0,3,3,1,0,0)$. Both are positive semidefinite. The
  [range proof](docs/range.md) checks five null vectors and excludes
  all 49 possible pairs of nonempty coordinate supports, including complex phases.
* **No cloning.** With a common blank and exact output vectors, a unitary
  would preserve the overlap $z$ and produce overlap $z^2$. The equation
  $z=z^2$ permits only zero or one. For rays the invariant is
  $s=|z|^2$, computed using unnormalized rational representatives.
  The zero and plus states give $s=1/2$ and $s-s^2=1/4$. The six cases
  include orthogonal, identical and global-phase controls. A global phase
  can change the vector equation while leaving the ray unchanged.

## Where binary64 decisions fail

| Input | Exact minimum eigenvalue | Rounded Cholesky pivot after basis change |
|---|---:|---:|
| Partial transpose at $p=1/3+10^{-11}$ | $-3/(4\cdot10^{11})$ | $2^{-55}$ |
| Trace-preserving Choi candidate | $-10^{-14}$ | $2^{-53}$ |

The Choi candidate has diagonal $1/2$ and corner coherences $1/2+10^{-14}$.
Each example has one critical block with diagonal $a$ and off-diagonal $b$.
The binary64 estimate $a-|b|$ is negative in both cases. A decision rule
allowing eigenvalues down to $-10^{-10}$ falsely accepts both.

A second experiment uses unshifted Cholesky. Change the block basis to
$(1,0),(1,2^{-18})$ before rounding each entry once to binary64.
This invertible congruence preserves inertia. The exact second pivot is
$2^{-36}(a-b^2/a)<0$, while rounding and cancellation give the positive
pivots above. This demonstration relies on the ill-conditioned basis.
[The experiment](src/qcert/drift.py) records the floating results in hex.
All PSD decisions use the original exact matrices.

## Kernel measurements

A single Linux x86-64 run used Python 3.14, C11 at `-O3`, 259 densities
per batch and two Kraus operators. Times are median process CPU
milliseconds per batch over seven samples for channel application, partial
transpose and trace check together. The C timings include calls through
`ctypes` and exclude packing. The Python reference uses an independent
integer real-block representation. Peak benchmark RSS was 29.98 MiB.
Timings depend on the machine and workload.

| Dimension | Python | Scalar C | AVX2 | AVX-512F | AVX-512F vs Python | AVX-512F vs scalar |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 8.8139 | 0.0570 | 0.0254 | 0.0195 | 451.85× | 2.92× |
| 4 | 30.4938 | 0.2214 | 0.0830 | 0.0522 | 584.70× | 4.24× |
| 8 | 232.3144 | 1.4041 | 0.4631 | 0.2732 | 850.47× | 5.14× |
| 9 | 324.3099 | 2.0649 | 0.6515 | 0.3636 | 892.02× | 5.68× |

The [kernel API](csrc/README.md) defines the layouts, ISA selection and
conservative overflow bounds. The fixtures use 8 fractional bits for
Kraus entries and 12 for densities. The output retains all 28 fractional
bits. The kernels support dimensions through nine. The caller supplies
valid buffers and checks whether inputs are physical states.

## Verification scope

[The corpus](data/certificates.jsonl) contains eight channel, eight
data-processing, three obstruction, nine Werner, one Horodecki, six
cloning and two rounding records. Each line has a fixed identifier and
proof. Gaussian entries are pairs of reduced rational strings. Python
recomputes the fixed roster and compares canonical bytes, including
order, types and framing. It never interprets untrusted input as an
arithmetic expression. The [C checker](csrc/certify.c) reads the
[integer projection](data/channels.txt) independently and proves Choi
positivity by Gram equality. It checks the eight channels only.

| Check | Result on all three ISA paths |
|---|---:|
| Exact unit tests | 47 passed |
| Independent C self-test | 5,328 checks |
| Python oracle | 53 batches, 666 matrices, 520 normalized densities |
| Batch and ISA comparisons | 159, zero differing bits |
| Kernel validation cases | 74 passed |
| Distinct source mutations | 136/136 killed |
| JSON Lines corruptions | 5,067/5,067 rejected |
| C stream corruptions | 1,027/1,027 rejected |

`make parity` runs each Python file with `-I -B`, `-I -O -B` and
`-I -B -W error`. Counts above are per run. A source mutant must
import successfully and then violate a checked identity or change a result.
Corruptions include coordinated Kraus and dilation changes. SIMD tests run
only on available paths and include scalar tails.

`make regenerate` rewrites the two reference files. Review any changes
before updating the checksums with `make manifest` in a Git checkout.
`SHA256SUMS` covers every tracked file except itself.

[MIT license](LICENSE)
