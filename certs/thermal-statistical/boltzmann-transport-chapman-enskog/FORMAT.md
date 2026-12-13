# Certificate format

Each JSONL file has one compact ASCII record per line with a final LF.
Rationals are reduced strings such as `"0"`, `"-1"` and `"7/4"`. Coordinates,
indices and growth signs are JSON integers. Indices start at zero.
Tensors flatten in row-major order. [SHA256SUMS](data/SHA256SUMS) uses
filenames relative to `data/`.

| File | Rows | Fields in order |
| --- | ---: | --- |
| [lattice](data/lattice.jsonl) | 4 | stencil, velocities, weights, tensors of rank 0 through 4 |
| [equilibrium](data/equilibrium.jsonl) | 1,197 | stencil, density, velocity, equilibrium, mass, momentum, equilibrium flux, post-collision populations |
| [channels](data/channels.jsonl) | 351 | model, four indices, populations, incoming product, outgoing product, lower and upper entropy-production bounds |
| [transport](data/transport.jsonl) | 294 | relaxation time, time step, gain, kinematic viscosity, sign of squared gain minus one |
| [gas](data/gas.jsonl) | 64 | $k_B,m,\mu,c_p,\kappa,\mathrm{Pr},\kappa_{\rm BGK},\mathrm{Pr}_{\rm BGK}$ |
| [knudsen](data/knudsen.jsonl) | 39 | mean free path, length, Kn, regime |
| [stress](data/stress.jsonl) | 57 | dynamic viscosity, velocity gradient, first-order stress |
| [drift](data/drift.jsonl) | 2 | named fields described below |

## Rational grids

Lattice velocities start with the origin, followed by nonzero vectors in
lexicographic order. Equilibrium density runs over $1/3,1,7/4$ and each
velocity coordinate independently runs from $-1$ to $1$ in thirds. The
input to relaxation adds $\rho/1000$ at each of $\pm e_x$ and subtracts
$2\rho/1000$ at rest. The step uses $\tau=5/4$. Signed populations are
retained to test algebra beyond the physical positivity domain.

Channel velocities are lexicographic signed unit axes for `four` and `six`.
The `reduced` bins have projections $-1,0,1$. Every participating index
independently takes population $1/3,1,2$. Inactive entries equal one.

The transport grid uses $\tau=n/32$ for $1\le n\le96$ plus $499/1000$
and $501/1000$, crossed with $\Delta t=1/5,1,3/2$. Each gas input takes
$1/7,1,3/2,5$. Lengths $1/13,1,20$ combine with Kn values given by the
following thousandths.

```text
1  9  10  11  99  100  101  999  1000  9999  10000  10001  100000
```

Stress cases use viscosities $1/5,1,7/3$. Gradients include the nine
elementary matrices and ten more matrices whose flattened entry $j$ is
$(((j+1)k\bmod17)-8)/7$ for $0\le k<10$.

## Binary32 replay

The trace fields are `case`, `f`, `tau`, `post32` and `drift32`. Here D2Q9
uses lexicographic $(c_x,c_y)$ order **including** the origin. Each input
population is exactly representable. Accumulate density and momentum
left to right from zero. Divide momentum by density, then evaluate
the following expressions, rounding constants and each arithmetic
operation to binary32 with nearest-even ties. Products and sums round
separately.

```text
speed2 = ux*ux + uy*uy
d      = cx*ux + cy*uy
shape  = ((1 + 3*d) + 4.5*(d*d)) - 1.5*speed2
target = (w*rho)*shape
post   = f + (1/tau)*(target - f)
```

The first drift component subtracts the two sequentially rounded mass
sums exactly. The other three sum the represented changes as rationals
against $1,c_x,c_y$. The verifier uses integer quotient and remainder
for rounding. Its domain covers zero and the finite normal range needed
by the traces. It rejects unsupported exponents.

| Case | Sequential mass drift | Exact sum of represented changes | Momentum drift |
| --- | ---: | ---: | --- |
| nonequilibrium | $2^{-23}$ | $2^{-24}$ | $(-2^{-27},-2^{-27})$ |
| fixed_point | $-2^{-23}$ | $-61/2^{29}$ | $(11/2^{29},7/2^{29})$ |

The second input has $u_x=u_y=4/1839$. Initially $f_1 f_7=f_3 f_5$.
After the step the two rounded products differ by $-2^{-30}$.
This witness concerns one opposite-axis channel.

## Native grid

The native engine generates its own arrays. For D2Q9, $\rho=1,\ldots,16$,
$u=(x,y)/8$ with $x,y=-7,\ldots,7$ and $\tau=t/4$ with $t=1,\ldots,12$.
The incoming distribution is the product of $(7-x,2,7+x)/16$ and the
corresponding law for $y$, times density. Input and equilibrium use
scale $D=4608$, post-collision values use $tD$. Direction masks use
bit $3(c_y+1)+(c_x+1)$. The engine tests 6 equilibrium moments, 3 input
and 3 output moments, and 4 masks for negative and zero entries.

Rate cases use $\tau=p/q$ with $1\le p,q\le2^{58}$. The viscosity at unit
time step is stored as $(2p-q)/(6q)$. Test cases include $q=2p$ and
its immediate integer neighbors. Positive pair factors are at most
55,000. Products fit unsigned 32 bits, and the squared product difference
fits signed 64 bits because $55000^4<2^{63}$. The SIMD code widens
unsigned products before applying signed differences. The complete
field order is in [kinetic.h](native/kinetic.h).
