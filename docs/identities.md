# Identities and counterexamples

The arguments below apply to the stated families. The files in [data](../data)
supply finite rational instances of the algebra in those arguments. A zero
residual means exact equality after reduction of the fractions.

## Reading a record

Matrix rows and vectors are arrays. Site indices start at zero and grids use
row-major order. Each record is self-contained.

| File | Field conventions |
| --- | --- |
| `ou` | `C` is the current covariance and `S` is stationary. `dm` and `dC` are time derivatives. `H` maps position to stationary current per unit density. General rows leave `K` empty and set unused thermal parameters to zero. |
| `discrete` | `m0,v0` give initial moments and `m,v` give moments after `n` steps. `s` is the fixed variance and `corr` is the stationary covariance at lag `k`. |
| `graph` | `dp,chi,loss` are evaluated at `p`. `J,lower` give the current matrix and entropy production lower bound at `pi`. Each entry of `cycles` is a chord source, chord target and product ratio. |
| `noise` | `center` is the zero of the written drift. `correction` is the induced drift there. `ito,strat` are the stationary modes. |
| `cfl` | `n` counts sites. `p,q` are the initial spike and its Euler update. `factor` is the alternating eigenvalue. |

## Moment evolution and stationary current

Use $dX=-AX\,dt+\sqrt{2}\,B\,dW$ with standard Brownian motion and
$D=BB^\top\succ0$. This gives the same normalisation as white noise with
covariance $2I\delta(t-t')$. Applying the product rule to $X_i X_j$ adds
$2D_{ij}\,dt$. For $m=E[X]$, $R=E[XX^\top]$ and $C=R-mm^\top$,

$$
\dot m=-Am,\qquad \dot R=2D-AR-RA^\top,\qquad
\dot C=2D-AC-CA^\top.
$$

Suppose $S\succ0$ satisfies $AS+SA^\top=2D$. For a complex eigenvector
$A^\top v=\lambda v$, we have
$\operatorname{Re}(\lambda)v^*Sv=v^*Dv>0$. Thus $E_t=\exp(-tA)$ decays.
Differentiation gives $m(t)=E_t m(0)$ and
$C(t)=S+E_t(C(0)-S)E_t^\top$. In particular the stationary covariance is
unique. The checker tests the ODE through $R$, and verifies positive
definiteness by exact Schur complements. It never needs a numerical matrix
exponential.

The Fokker–Planck equation is $\partial_t\rho=-\nabla\cdot J$ with
$J=-Ax\rho-D\nabla\rho$. For the centred Gaussian with covariance $S$,

$$
J=Hx\rho,\qquad H=DS^{-1}-A,\qquad
\frac{\nabla\cdot J}{\rho}=\operatorname{tr}H-x^\top S^{-1}H x.
$$

The Lyapunov equation makes $HS=D-AS$ skew-symmetric. Consequently
$S^{-1}H$ is skew-symmetric and $\operatorname{tr}H=0$. The verifier
checks both coefficients. With all coordinates even under time reversal,
detailed balance requires the stronger condition $H=0$.

Write $\theta=k_BT$ and let $\gamma>0$ be the drag. For a harmonic potential
$V=x^\top Kx/2$, $K=K^\top\succ0$, Einstein diffusion $D=(\theta/\gamma)I$
and drift $A=K/\gamma$ give $S=\theta K^{-1}$. The resulting density is
proportional to $\exp(-V/\theta)$ and $AS=D$. Each coordinate satisfies
$E[X_i(KX)_i]/2=\theta/2$. In units where $K=\gamma^2 I$, this gives
$A=\gamma I$ and $S=(\theta/\gamma^2)I$. Kinetic equipartition uses
**mass** $m_{\rm p}$ in $m_{\rm p}E[v^2]/2=\theta/2$.
[The Kramers example](kramers.md) treats velocity explicitly.

For a driven planar process take

$$
A=\begin{pmatrix}\gamma&-\omega\\ \omega&\gamma\end{pmatrix},
\qquad
H=\begin{pmatrix}0&\omega\\-\omega&0\end{pmatrix}.
$$

The isotropic $D,S$ above still solve the stationary equation. For
$\omega\ne0$ the current circulates and the dimensionless entropy
production per unit time is

$$
\int J^\top D^{-1}J/\rho\,dx
=\operatorname{tr}(D^{-1}HSH^\top)=2\omega^2/\gamma>0.
$$

This uses a fixed nonconservative drive and even coordinates. A magnetic field
or a velocity that changes sign under physical time reversal requires specifying
the reversed dynamics. For the current convention see
[Godrèche and Luck, section 2](https://arxiv.org/pdf/1807.00694#page=6).

## Discrete propagator

Take independent innovations of mean zero and variance one, independent of
the initial state. Then $X_{n+1}=\alpha X_n+\sigma\eta_n$ gives
$m_{n+1}=\alpha m_n$ and $v_{n+1}=\alpha^2 v_n+\sigma^2$.
Subtract the fixed point $s=\sigma^2/(1-\alpha^2)$ for $|\alpha|<1$.
Iteration yields, for every integer $n\ge0$,

$$
m_n=\alpha^n m_0,\qquad v_n=s+\alpha^{2n}(v_0-s).
$$

At stationarity the future innovations have zero covariance with $X_n$.
Iteration and lag symmetry therefore give $C(k)=s\alpha^{|k|}$ for every
integer $k$. The normalised correlation is $C(k)/s$. Gaussian innovations
and $0<\alpha=e^{-\lambda\Delta t}<1$ give the sampled scalar OU process
with continuous diffusion $\lambda s$. Negative multipliers describe
alternating discrete correlations. The producer walks the recurrence and
the verifier evaluates the powers directly.

## Conservation and Kolmogorov's criterion

Let $W_{ij}$ be the rate from $i$ to $j$ with zero diagonal. For a column
probability vector, $L=W^\top-\operatorname{diag}(W\mathbf1)$ has zero
column sums. For any nonnegative off-diagonal rates,

$$
J_{ij}(p)=p_iW_{ij}-p_jW_{ji},\qquad
(Lp)_i=-\sum_j J_{ij}(p),\qquad \sum_i (Lp)_i=0.
$$

On a path, orient faces to the right and put zero flux at both ends.
The formula becomes $\dot p_i=J_{i-1/2}-J_{i+1/2}$.
The conservation test also covers all 64 directed supports on three sites,
including disconnected and one-way graphs.

For detailed balance assume a finite connected undirected support with
positive rates both ways. On a spanning tree, assign a root mass of one
and set $q_v/q_u=W_{uv}/W_{vu}$ on tree edges. These masses are positive
and unique up to scaling. Each remaining edge $u\to v$ closes a unique
cycle through the tree. Its forward product divided by its reverse product
is $q_uW_{uv}/(q_vW_{vu})$. All these ratios equal one exactly when the
normalised tree masses balance every edge. That distribution is stationary,
so by irreducibility it is $\pi$. Conversely, detailed balance makes the
mass ratios telescope on **every** cycle. Trees need no additional tests.

The producer merges components in lexicographic edge order. The verifier
removes the claimed chords, proves the remaining graph is a spanning tree,
recovers each path, and compares both oriented products. Each chord must
be the last edge in its cycle in that order. It also tests $L\pi=0$ and
the full matrix $J(\pi)$ independently.

## Quadratic dissipation and the H-theorem

Let $p,\pi$ be positive probabilities, $L\pi=0$, $u_i=p_i/\pi_i$ and
$c_{ij}=\pi_i W_{ij}$. Stationarity equates the incoming and outgoing sums
of $c$ at each vertex. Using this to combine the two square terms gives

$$
\chi^2=\sum_i \pi_i(u_i-1)^2,\qquad
-\dot\chi^2=-2\sum_i u_i(Lp)_i
=\sum_{i<j}(c_{ij}+c_{ji})(u_i-u_j)^2.
$$

For reversible rates $c_{ij}=c_{ji}$, so the coefficient is **twice** the
edge conductance. The sum with a single conductance is $-\dot\chi^2/2$.
For instance, with two unit rates, $\pi=(1/2,1/2)$ and $p=(3/4,1/4)$,
the single sum is $1/2$ and the full decay rate is $1$. On a connected
graph the squares vanish only for constant $u$, hence only for $p=\pi$.

For the relative entropy $H(p\mid\pi)=\sum_i p_i\log u_i$, reversibility
gives $-\dot H=\sum_{i<j}c_{ij}(u_i-u_j)(\log u_i-\log u_j)$.
For any two positive fluxes $a,b$ write $z=(a-b)/(a+b)$. On the interval
from $0$ to $|z|<1$ the integrand $1/(1-t^2)$ lies between $1$ and
$1/(1-z^2)$. Integrating and using $\log(a/b)=2\operatorname{atanh}z$ gives

$$
0\le \frac{2(a-b)^2}{a+b}
\le (a-b)\log(a/b)
\le \frac{2(a-b)^2}{(a+b)(1-z^2)}.
$$

With $a=p_iW_{ij}$ and $b=p_jW_{ji}$ this proves strict KL decay away
from equilibrium on a connected reversible graph. Only the rational
endpoints and equality conditions enter the checker.

At stationarity apply the same inequality to $a=c_{ij}$ and $b=c_{ji}$.
The sum of the middle terms is the
[Schnakenberg entropy production rate](https://arxiv.org/abs/2204.00875)
in units of $k_B$. For clockwise rates 2 and reverse rates 1 on three
sites, $\pi_i=1/3$, each clockwise current is $1/3$, and the cycle ratio
is $8$. The production is $\log 2\ge2/3>0$, while both divergences from
$\pi$ are constant at zero. Interpreting the entropy flux as heat divided
by temperature requires a thermal bath and local detailed balance.

## Multiplicative noise and stationary modes

On a reflecting interval $[0,1]$, use **standard** Brownian increments and
$D=\sigma^2/2$. Compare the same written drift $f=-\gamma(x-c)$ under
Itô and Stratonovich integration. For $\sigma=a+bx>0$ the latter adds
$\sigma\sigma'/2=D'/2$ to the Itô drift. This convention dependence is
discussed by [Lau and Lubensky](https://arxiv.org/abs/0707.2234).

Zero current gives $D\rho'/\rho=f-\lambda\sigma b$ with $\lambda=1$ for
Itô and $\lambda=1/2$ for Stratonovich. The right side has slope
$-\gamma-\lambda b^2<0$. Whenever both roots are interior they are the
unique modes and

$$
x_\lambda=\frac{\gamma c-\lambda ab}{\gamma+\lambda b^2},\qquad
x_{1/2}-x_1=\frac{\gamma b(a+bc)}{2(\gamma+b^2)(\gamma+b^2/2)}.
$$

Thus the shift has the sign of $b$ and vanishes exactly for additive noise
in this family. The interior hypothesis matters. With $f=-x$ and
$\sigma=1+x$, the two right sides are strictly negative throughout the
interval, so both maxima lie at zero despite a nonzero correction.

## Explicit Euler on a diffusion lattice

On an even periodic chain of at least four sites let $h=r\Delta t\ge0$.
The step matrix has centre weight $1-2h$ and two neighbour weights $h$.
Each column sums to one, so $2h\le1$ preserves the simplex. Above that
threshold a unit spike has a negative centre after one step. The alternating
left eigenvector $e_j=(-1)^j$ gives

$$
e^\top p^n=(1-4h)^n e^\top p^0.
$$

The projection of a spike starts at $\pm1$ and grows without bound with
alternating sign for $2h>1$. At equality its magnitude is constant.
A uniform distribution remains fixed for every step size.

Boundary conditions matter for growth. A reflecting three-site path at
$h=3/5$ has a negative centre weight $-1/5$ and eigenvalues
$1,2/5,-4/5$. The step is bounded under iteration. The verifier checks
all three independent eigenvectors explicitly.
