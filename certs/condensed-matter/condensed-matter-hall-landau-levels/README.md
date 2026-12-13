# Landau levels and Hall transport

This repository checks exact Hall tensor inverses, orbital degeneracy,
Středa slopes and Hofstadter gap labels. The arithmetic uses integers and
reduced fractions. A separate spectral calculation establishes which gaps
are open. The generator, Python verifiers and C11 kernels share data only.

## Run

```sh
make check
```

Use Linux, Python 3.10 or later, `make`, `sha256sum`, and a C11 compiler
with target attributes, ASan and UBSan. No Python packages or network
access are required. The default run sets `OMP_NUM_THREADS=1` and checks
the following.

- Regenerate all eight JSONL files in a temporary directory, compare every
  byte, and verify [SHA256SUMS](SHA256SUMS).
- Run the Python checks under `-I -B`, `-I -O -B` and `-I -B -W error`.
  Each mode exercises 124,159 in-memory mutations and 11 file corruptions.
- Compare the native accept masks against exact expected bits, including
  106,002 injected faults, 12 malformed inputs and 3 corrupted files.
  Run the native suite with both sanitizers, then benchmark the optimized build.

`make bench` runs the optimized verifier and timings. `make regenerate`
replaces the tracked data and checksums. `make clean` removes the executables.

## Results

| Table | Rows | Checked property |
| --- | ---: | --- |
| [levels](data/levels.jsonl) | 64 | $E_n=n+1/2$ in cyclotron units |
| [landau](data/landau.jsonl) | 304 | $N_\Phi=BA/\Phi_0$, 72 distinct fillings, 608 orbital counts |
| [hall](data/hall.jsonl) | 12,408 | Both matrix products equal the identity and both determinants multiply to one |
| [drude](data/drude.jsonl) | 720 | Positive longitudinal resistivity and a nonzero slope on every interval |
| [gaps](data/gaps.jsonl) | 5,004 | Unique strict TKNN labels, zero particle–hole exceptions |
| [centers](data/centers.jsonl) | 87 | Two boundary labels, zero strict labels, a Dirac touching at zero energy |
| [bands](data/bands.jsonl) | 269 | 5,273 isolated bands or band groups, zero total Chern number per flux |
| [drift](data/drift.jsonl) | 84 | Independent binary32 rounding replay and exact errors in the stored matrices |

### Why two longitudinal zeros coexist

For $\sigma_{xx}=a$, $\sigma_{xy}=b$ and $\sigma_{yx}=-b$, the first row of
$\sigma^{-1}$ is $(a,-b)/(a^2+b^2)$. At $a=0$ and $b=\nu\ne0$ this is
$(0,-1/\nu)$. The Hall field is transverse, so it dissipates no power.
A scalar reciprocal loses that transverse term. The data include 472 pure
Hall responses, 147 zero-Hall controls and 11,789 strict scalar discrepancies.

[The transport proof](TRANSPORT.md) gives the torus boundary conditions,
the integer and Laughlin/Jain filling laws, and the fixed-parameter Drude
obstruction. The Středa derivative assumes a fixed-chemical-potential
incompressible branch. The checks certify its density law and slope.

At $(a,b)=(10^{-5},1)$, binary32 drops the small square. Both rounded
identity checks still return one. With $b=1/3$ both return $1-2^{-24}$.
[The rounding proof](DRIFT.md) distinguishes the rounded tests from exact
evaluation of the stored matrices.

### Which Chern numbers exist

Take every reduced flux $0<p/q<1$ with $2\le q\le29$. For the isotropic
nearest-neighbor square lattice, use the
[TKNN window condition](https://arxiv.org/abs/1308.3334). In gap $r$,

$$
r=s_r q+t_r p,\qquad 2|t_r|<q,\qquad
n_r=\frac rq=s_r+t_r\frac pq .
$$

Multiplication by $p$ permutes the residues modulo $q$. Center the residue
$r p^{-1}$ to obtain $t_r$, then divide $r-t_rp$ by $q$ to obtain $s_r$.
Two strict representatives would differ by a multiple of $q$ of magnitude
less than $q$, so they coincide. Reflection sends $(s,t)$ to $(1-s,-t)$.
On a gap branch with those labels the density slope in flux is $t$.
[The verifier](tknn_verify.py) searches all candidates independently
and recovers every gap label by summing band charges.

For even $q$, $p$ is odd. At $r=q/2$, both $\pm q/2$ satisfy the
congruence and neither lies inside the window. [The spectral proof](DIRAC.md)
uses the Harper recurrence to establish the linear touching and exact
polynomial gcds to exclude every other contact in the table.

Set $t_0=t_q=0$. Between successive defined indices $i<j$ the Chern
number is $t_j-t_i$. These differences telescope to zero. For odd $q$
this gives all $q$ individual band charges. For even $q$ the central
pair has one joint charge. Either formal boundary choice splits that
charge into two increments with the same sum. The individual Chern
numbers of the touching bands are undefined.

## Native verification

The [reader](native/verify.c) validates coverage and parses bounded
integers into contiguous `int64_t` columns. It fetches the actual mirrored
gap label from the complementary row. The [kernels](native/kernels.c)
check the equation, window and reflection, plus the tensor identities
$ux-vy=D$, $uy+vx=0$ and $D=u^2+v^2>0$.

Runtime CPU detection enables four-lane AVX2 and eight-lane AVX-512F
where available. Scalar code handles tails and unsupported targets.
Multiplicands have magnitude at most $10^6$. Signed 32-by-32-bit products
and sums fit exactly in 64 bits. The AVX-512F path needs no AVX-512DQ
instructions. The build disables automatic vectorization for the baseline.

Each benchmark reports the median of seven samples in nanoseconds per row.
A sample processes over four million rows after warm-up. Engine order
rotates. Timings include mask writes and exclude parsing and mutation tests.
Speedup is the scalar median divided by the engine median on the same table.

[Apache License 2.0](LICENSE)
