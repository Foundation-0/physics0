# Shallow-water jumps and KdV certificates

Exact rational certificates for the wet Saint-Venant system, stationary
hydraulic jumps, KdV and modified KdV. The polynomial proofs work with
indeterminates. The 311 saved records provide explicit laws, examples and
counterexamples that a second implementation can check independently.

## Run

Use Python 3.10 or later with its standard library, Make, `sha256sum` and a
C11 compiler supporting the flags in the [Makefile](Makefile). The full
check needs the address and undefined-behavior sanitizer runtimes.

```sh
make check
make bench
```

`make check` sets `OMP_NUM_THREADS=1`, checks the manifest, regenerates
the files in memory and runs `verify.py` with `-I -B`, `-I -O -B` and
`-I -B -W error`. It then runs the optimized and sanitized native tests.
Each Python run requires 5,503 fault rejections, including corrupted fields,
coefficients, signs, missing files and altered files with recomputed hashes.

* `python3 -I -B replay.py` verifies the stored mathematics without importing
  the producers. It uses Taylor coefficients for jets, a direct nonlinear
  PDE check for solitons and a separate binary32 rounding algorithm.
* `make data` rewrites the three JSONL files and [SHA256SUMS](SHA256SUMS).
  Fractions are reduced strings. Records use sorted keys, ASCII and LF.
* `make bench` reports median scalar, AVX2 and AVX-512F timings for available
  kernels. The [native engine](native/README.md) generates its own inputs
  and compares 13 signed 64-bit results per row against a separate reference.
  It checks 65,539 rows per backend, every tail length and 5,095 faults
  when both SIMD paths are available. Timing ratios depend on the machine.

| Certificate file | Contents |
| --- | --- |
| [water.jsonl](data/water.jsonl) | 105 characteristic states, 60 compressions, 60 expansions, 2 binary32 failures |
| [jets.jsonl](data/jets.jsonl) | 5 KdV and 5 mKdV density-flux pairs, Miura expansion, Lax coefficients |
| [waves.jsonl](data/waves.jsonl) | 8 solitary waves, 28 overtakes, 36 breaking profiles |

## Saint-Venant characteristics

Put $q=hu$, $h,g>0$, $c^2=gh$ and $c>0$. For the conservation law with
flux $(q,q^2/h+gh^2/2)$, [water.py](water.py) checks

$$
A=\begin{pmatrix}0&1\\c^2-u^2&2u\end{pmatrix},\qquad
A(1,\lambda_\pm)^T=\lambda_\pm(1,\lambda_\pm)^T,\qquad
\lambda_\pm=u\pm c.
$$

For $R_\pm=u\pm2c$, $h\nabla_{h,q}R_\pm=(-u\pm c,1)$ is a left
eigenvector, so $(\partial_t+\lambda_\pm\partial_x)R_\pm=0$ on smooth
solutions. The examples use rational $c$. The sign of
$\lambda_-\lambda_+=gh(\mathrm{Fr}^2-1)$ distinguishes subcritical,
critical and supercritical flow, with $\mathrm{Fr}^2=u^2/(gh)$.

### Rankine–Hugoniot conditions and the Bélanger relation

Orient a stationary jump along a **common discharge** $q>0$. This is the
mass condition. Set $r=h_2/h_1>0$, $f=\mathrm{Fr}_1^2$ and
$M_i=q^2/h_i+gh_i^2/2$. The momentum condition factors exactly as

$$
\frac{2r(M_1-M_2)}{g h_1^2}=(r-1)[2f-r(r+1)].
$$

For distinct depths the fluxes agree if and only if $2f=r(r+1)$,
equivalently $(2r+1)^2=1+8f$. Equal depths impose no such restriction on $f$.
On the conjugate branch,

$$
2(f-1)=(r-1)(r+2),\qquad
2r^2(1-\mathrm{Fr}_2^2)=(r-1)(2r+1).
$$

Thus $r>1$ forces $\mathrm{Fr}_1^2>1>\mathrm{Fr}_2^2$. The slower
characteristic changes from positive to negative across the stationary
front and the faster one stays positive. A critical or subcritical inflow
cannot support this Lax compression. With $E=h+u^2/(2g)$,

$$
\Delta E=E_1-E_2=\frac{(h_2-h_1)^3}{4h_1h_2}.
$$

The mechanical energy flux drops by $gq\Delta E$ per unit density.
Reversing the depths at fixed positive discharge gives an expansion with
negative dissipation and the opposite characteristic ordering.

### Cancellation at a weak jump

Both examples use $r=1001/1000$, $u_1=1$, $u_2=1/r$ and
$g=2q^2/[h_1h_2(h_1+h_2)]$. Round each input and arithmetic operation to
binary32, nearest with ties to even. Compute each head as `h+(u*u)/(2*g)`.

| $h_1$ | Exact loss | Binary32 subtraction | Binary32 factored cubic |
| --- | --- | --- | --- |
| 1 | 1/4004000000 | 0 | 4499731/18014398509481984 |
| 5 | 1/800800000 | −1/2097152 | 11248523/9007199254740992 |

Both rounded cubics retain the sign with relative error below $10^{-3}$.
The producer rounds exact rationals. [Replay](replay_water.py) compares
distances to neighboring binary32 bit patterns.

## Differential polynomials

Use $D=\partial_x$ and $u_j=D^j u$. For $u_t=-6uu_1-u_3$,
[jets.py](jets.py) constructs the flux $J$ of each density by eliminating
the highest jet in $-\partial_t\rho$. It differentiates the result again
and requires every coefficient of $\partial_t\rho+DJ$ to vanish.

$$
\begin{aligned}
\rho_1&=u, & \rho_2&=u^2/2,\\
\rho_3&=u^3-u_1^2/2,\\
\rho_4&=5u^4/2-5u u_1^2+u_2^2/2,\\
\rho_5&=7u^5-35u^2u_1^2+7u u_2^2-u_3^2/2.
\end{aligned}
$$

In the stored polynomials, `["-1/2",[1,1]]` means $-u_1^2/2$ and `[]`
means zero. Fluxes have zero constant term. For example, $J_1=3u^2+u_2$
and $J_2=2u^3+u u_2-u_1^2/2$. Periodicity or vanishing boundary flux
makes the spatial integrals constant.

### Miura map and commutator order

For $w=v^2+v_x$, the minus-sign KdV equation factors before imposing any
equation on $v$. Jet indices `-2` and `-1` encode $v_t$ and $v_{xt}$.

$$
w_t-6ww_x+w_{xxx}=(2v+D)(v_t-6v^2v_x+v_{xxx}).
$$

Substitution of $u=-w$ in both density and flux gives the five mKdV laws.
For $L=-D^2+w$ and $P=-4D^3+6wD+3w_x$, use $[A,B]=AB-BA$. Then

$$
[P,L]=PL-LP=6ww_x-w_{xxx}=L_t,\qquad [L,P]=-L_t.
$$

Writing $[L,P]=L_t$ requires the reversed bracket convention or reversing
the evolution. The verifier rejects the opposite sign for this flow. It
normal-orders the products through $D^5$. [Replay](replay_jets.py) applies
both products to $e^{zx}$ at six distinct $z$, determining every coefficient
of the operator polynomial.

## Solitons and dispersion

Write $\theta_i=2\kappa_i x-8\kappa_i^3 t+\theta_{i0}$, $X_i=e^{\theta_i}$
and $u=2\partial_x^2\log\tau$. [waves.py](waves.py) collects the coefficients
of $(D_x^4+D_xD_t)\tau\cdot\tau$ using the Hirota differences of exponential
rates. All three coefficients for $\tau=1+X_1$ and all nine for

$$
\tau=1+X_1+X_2+A_{12}X_1X_2,\qquad
A_{12}=\left(\frac{\kappa_1-\kappa_2}{\kappa_1+\kappa_2}\right)^2
$$

vanish as integer polynomials after clearing denominators. Dividing the
bilinear form by $2\tau^2$ gives $F_{xt}+F_{xxxx}+6F_{xx}^2$ for
$F=\log\tau$. Twice its spatial derivative is the plus-sign KdV residual.
[Replay](replay_waves.py) clears $\tau^5$ directly in that nonlinear PDE.

For $\kappa_1>\kappa_2>0$, $0<A_{12}<1$. In the fast frame $X_2$ tends
from zero to infinity. Removing the dominant exponential leaves $1+X_1$
before and $1+A_{12}X_1$ after. The slow frame has the reverse change.
Each pulse keeps its peak $2\kappa_i^2$ and speed $4\kappa_i^2$.
The exact shift factors $e^{2\kappa_i\Delta x_i}$ are $1/A_{12}>1$ for the
fast pulse and $A_{12}<1$ for the slow pulse. No logarithmic approximation
enters the sign test.

## Hopf–Burgers gradient catastrophe

Dropping dispersion gives $u_t+6uu_x=0$. A characteristic from label
$\xi$ carries $u_0(\xi)$ to $x=\xi+6tu_0(\xi)$, so

$$
u_x=\frac{u_0'(\xi)}{1+6tu_0'(\xi)},\qquad
t_b=-\frac{1}{6m},\quad m=\min_\xi u_0'(\xi)<0.
$$

For an attained negative minimum, the Jacobian is at least $1+6tm>0$
until $t_b$. At a minimizer the slope diverges to $-\infty$.
Nonnegative slopes give no finite forward breaking time by this mechanism.

For $u_0=b-py/(1+k^2y^2)$, $y=\xi-\xi_0$, $p,k>0$, the derivative exceeds
$-p$ by $p z(3+z)/(1+z)^2$ with $z=k^2y^2$. At $2t_b$, labels
$\xi_0,\xi_0\pm1/k$ reach one point with three distinct velocities.
A smooth travelling profile without dispersion would satisfy
$(6u-c)u'=0$, which precludes a nonconstant smooth pulse. The solitary-wave
check shows the nonzero advective residual cancels exactly against $u_{xxx}$.

[Apache-2.0](LICENSE)
