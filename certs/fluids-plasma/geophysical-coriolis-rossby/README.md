# Geostrophic balance, Rossby waves and Arakawa conservation

Exact rational checks cover two-depth geostrophic balance, β-plane stretching,
Rossby propagation and periodic Jacobians. A 3 × 5 example gives a finite-time
pole for the centered spatial discretization. The Arakawa average holds the
same initial state fixed.

## Reproduce

Run `make check` on Linux with Python 3.10+, Make, `sha256sum` and a C11
compiler supporting the flags in the Makefile and both address and undefined
behavior sanitizers. The Python code uses only the standard library.

The suite sets `OMP_NUM_THREADS=1`, verifies `SHA256SUMS`, reconstructs the
data in memory, and runs every Python program under `-I -B`, `-I -O -B` and
`-I -B -W error`. It tests optimized, sanitized and scalar-only binaries.
`make bench` repeats the timings. `make regenerate` rewrites the data and
manifest. `make clean` removes the binaries.

| Input | Records | Coverage |
|---|---:|---|
| [balance.jsonl](data/balance.jsonl) | 12 | 520 cells per depth, both signs of $f$ |
| [waves.jsonl](data/waves.jsonl) | 1,011 | 405 westward, 204 stationary and 402 eastward zonal group velocities |
| [grids.jsonl](data/grids.jsonl) | 36 | 5,597 cells, widths 3 through 32, including constant and checkerboard states |

[generate.py](generate.py) expands each cell's neighbor ring and clears wave
denominators. [verify.py](verify.py) instead composes whole-field difference
operators over `Fraction` and differentiates the implicit dispersion equation.
[proofs.py](proofs.py) collects integer polynomial coefficients. These programs
share no project imports. The C verifier reads checked integers over a pipe
and generates a second test population independently.

## Rotation and stretching

Let $x$ point east and $y$ north. Write $R(u,v)=(-v,u)$ for the horizontal
action of the upward unit vector crossed with velocity. For constant reference
density $\rho_0>0$ and $f\ne0$,

$$
\mathbf u_g=\frac{R\nabla_h p}{\rho_0 f},\qquad
fR\mathbf u_g=-\frac{\nabla_h p}{\rho_0},\qquad
\mathbf u\cdot fR\mathbf u=-fuv+fvu=0.
$$

Centered periodic differences commute, so constant $f$ gives zero divergence.
Depth $z$ increases **downward**. With layer density $\rho$ and thickness $h$,
$p(z+h)=p(z)+gh\rho$ gives
$f[\mathbf u_g(z+h)-\mathbf u_g(z)]/h=(g/\rho_0)R\nabla_h\rho$.
The two velocities satisfy both balance components separately.

For $f=f_0+\beta y$, away from $f=0$, the divergence of the rotated pressure
gradient yields the local [Sverdrup relation](https://uhslc.soest.hawaii.edu/ocn620/notes/sverdrup-balance.html).

$$
0=\nabla_h\cdot(f\mathbf u_g)=f\nabla_h\cdot\mathbf u_g+\beta v_g,
\qquad
\beta\int_0^H v_g\,dz=f[w(H)-w(0)].
$$

Here $w$ is positive downward and $\partial_z w=-\nabla_h\cdot\mathbf u_g$.
The transport check assumes a depth-independent horizontal flow. It covers
the stretching identity without specifying any wind forcing. The symbolic
proof uses arbitrary local pressure gradients and second derivatives. A
second check differentiates polynomial fields exactly at 162 rational points.

A centered grid has a different product rule. On interior rows of a strip,

$$
D_y(fv)_j=f_jD_yv_j+\beta(v_{j+1}+v_{j-1})/2.
$$

We wrap the longitude and keep linear $f$ unwrapped in latitude. All 364
interior cells give zero residual with this average. Using $v_j$ instead
fails at all 364.

## Zonal Rossby propagation

Use the [linear dispersion law](https://uhslc.soest.hawaii.edu/ocn620/notes/rossby-waves.html)
with no background flow. For $\beta>0$, $k_x\ne0$ and $\gamma=R_d^{-2}\ge0$,
$D=k_x^2+k_y^2+\gamma>0$. Thus $\omega D=-\beta k_x$ gives
$c_{px}=\omega/k_x=-\beta/D<0$ for either sign of $k_x$. Differentiating
at fixed $k_y,\beta,\gamma$ gives

$$
D c_{gx}+2k_x\omega+\beta=0,\qquad
c_{gx}=\frac{\beta(k_x^2-k_y^2-\gamma)}{D^2}.
$$

The sign follows from the numerator. Long zonal waves below
$k_x^2=k_y^2+\gamma$ carry energy westward. The boundary has zero zonal
group velocity. Short zonal waves above it carry energy eastward while
phase travels westward. The checks cover all three regimes for both
$\gamma=0$ and $\gamma>0$.

## Periodic Jacobians

Rows increase with $y$, columns with $x$. On the unit grid let $a=\psi$,
$b=\zeta=\Delta_h a$ with the five-point Laplacian. Using centered differences,
define the [three forms](https://doi.org/10.1016/0021-9991(66)90015-5)
in streamfunction-first order.

$$
\begin{aligned}
P=J^{++} &= D_x a\,D_y b-D_y a\,D_x b,\\
Q=J^{+\times} &= D_x(aD_y b)-D_y(aD_x b),\\
S=J^{\times+} &= D_y(bD_x a)-D_x(bD_y a),\\
J_A &= (P+Q+S)/3.
\end{aligned}
$$

Periodicity makes each difference skew-adjoint. Commuting differences give
$\sum P=0$ and the fluxes telescope. Swapping the inputs negates $P$ and
interchanges $Q$ with $-S$, so $J_A$ is antisymmetric. Summation by parts
gives the following moments, where $e=\sum aP$ and $s=\sum bP$.

| Moment | $P$ | $Q$ | $S$ | $J_A$ |
|---|---:|---:|---:|---:|
| $\sum J$ | 0 | 0 | 0 | 0 |
| $\sum aJ$ | $e$ | $-e$ | 0 | 0 |
| $\sum bJ$ | $s$ | 0 | $-s$ | 0 |

For $b_t=-J$, the discrete energy $E=-\sum ab/2$ and enstrophy
$Z=\sum b^2/2$ obey $E'=\sum aJ$, $Z'=-\sum bJ$ by Laplacian symmetry.
The polynomial verifier groups products related by a common translation
because each has the same sum over the torus. All required coefficients
cancel for arbitrary periodic fields, including when offsets coincide.

The first grid has rows `[1,1,0,0]`, `[0,0,-1,0]` and two zero rows. It gives
$e=1/4$ and $s=-1/2$. Therefore a constant combination $pP+qQ+rS$ preserving
both moments for every grid requires $p=q$ and $p=r$. Normalization
$p+q+r=1$ uniquely gives thirds within this three-form family.

### An exact growing solution

Take the second grid, with $\psi_0$ given by

```text
0   0   0   0   0
0  -7  -6   6   7
0   7   6  -6  -7
```

The five-point Laplacian gives the middle row of $\zeta_0$ as
`[0,29,29,-29,-29]`, its negative on the last row, and zeros on the first.
Cellwise, $4P=-\zeta_0$ and $J_A=0$. By bilinearity, setting
$(\psi,\zeta)=A(t)(\psi_0,\zeta_0)$ in $\zeta_t=-P$ gives $A'=A^2/4$.
With $A(0)=1$,

$$
A(t)=\frac{4}{4-t},\quad E(t)=754A(t)^2,\quad Z(t)=3364A(t)^2.
$$

Both invariants diverge as $t\uparrow4$ for this continuous-time grid
equation. The Arakawa equation has the stationary solution $A=1$.
This example makes no claim about singularities of the continuum flow
or conservation by a particular time integrator.

## Floating-point cancellation

[drift.py](drift.py) uses $p_i=i^2\bmod 11$ for row-major indices 0 through
15 on a 4 × 4 torus, $\rho_0=1$, $f=7$, $\psi=p/7$. It rounds each operation
and accumulates in row order. A rational nearest-even implementation checks
every intermediate. The first three columns are maximum absolute residuals.

| Format | Balance | Work | Divergence | $\sum\psi J_A$ | $\sum\zeta J_A$ |
|---|---:|---:|---:|---:|---:|
| Rational | 0 | 0 | 0 | 0 | 0 |
| binary32 | $2^{-22}$ | $2^{-24}$ | $2^{-25}$ | $-17/2^{31}$ | $-1949/2^{33}$ |
| binary64 | $2^{-50}$ | $2^{-51}$ | $2^{-54}$ | $-3/2^{59}$ | $-11/2^{56}$ |

## Native verification and timing

[native/](native/) dispatches to scalar and each supported AVX2 or AVX-512F
target after checking CPU and OS support. Vector lanes use signed 32 × 32
products widened to 64 bits. Arrays and reductions use `int64_t`. Scalar
tails handle incomplete vectors. No global vector target is required.

* Each grid side is 3 to 64 and $|\psi|\le100$. The stored fields are
  $\zeta,4P,4Q,4S,12J_A$. Their absolute bounds are 800, 640000, 640000,
  640000 and 1920000. Even a partial moment is bounded by
  $4096\cdot800\cdot1920000=6291456000000$.
* Wave integers `x y b g l` represent $(k_x,k_y,\beta,\gamma)=(x/l,y/l,b/l,g/l^2)$.
  The bounds are $1\le |x|,b,l\le100$, $|y|\le100$ and $0\le g\le10000$.
  With $d=x^2+y^2+g$, the output ratios are $(-bx)/d$ and
  $bl(x^2-y^2-g)/d^2$, plus the group sign. The largest denominator is
  900000000 and the group numerator magnitude is at most 200000000.

The native self-test compares all active bytes for 63 grids and 65,672
waves. A separate pass compares every stored grid and wave with the
rational verifier. Fault injection changes polynomial signs and weights,
record fields, stream tokens, grid cells, invariant sums and dispersion
columns. Each native engine must reject all 13 output faults through both
byte comparison and independent equation checks.

`make bench` reports the median of five process CPU timings. Each sample
uses 1,024 repetitions of a 64 × 64 grid or 4,096 repetitions of 1,024 waves.
Inputs are prepacked. Grid time includes the Laplacian, its halo, all four
Jacobians and the three Arakawa reductions. Automatic vectorization is off
for the scalar baseline. Each sample's outputs must match before reporting.
Speedups depend on the host and compiler.

Licensed under [Apache-2.0](LICENSE).
