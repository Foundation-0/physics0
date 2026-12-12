# Equations and verification limits

## Vortices in the plane

Use time $\tau=t/(2\pi)$ and $J(x,y)=(-y,x)$. The Biot–Savart velocity
of a noncoincident point $z_i$ is

$$
v_i=\frac{dz_i}{d\tau}=\sum_{j\ne i}
\Gamma_j\frac{J(z_i-z_j)}{d_{ij}},\qquad
d_{ij}=\lVert z_i-z_j\rVert^2 .
$$

[The point-vortex module](../src/vortices.py) takes rows $(\Gamma_i,x_i,y_i)$.
Circulations are fixed and nonzero. It computes $\Gamma=\sum_i\Gamma_i$,
$P=\sum_i\Gamma_i(y_i,-x_i)$, $I=\sum_i\Gamma_i\lVert z_i\rVert^2$ and
$\dot d_{ij}=2(z_i-z_j)\cdot(v_i-v_j)$ in increasing pair order. For
$w_{ij}=\Gamma_i\Gamma_j$ it checks

$$
M=\sum_{i<j}w_{ij}d_{ij}=\Gamma I-P\cdot P,\qquad
-4\pi H=\sum_{i<j}w_{ij}\log d_{ij}.
$$

The second equality defines the Hamiltonian convention. The five entries in
`derivatives` are $\dot P_x,\dot P_y,\dot I,\dot M,-4\pi\dot H$. All vanish,
including $\sum w_{ij}\dot d_{ij}/d_{ij}$ for the last entry.
`compare` tests two labelled snapshots. Their energies agree exactly when
the product of distance ratios raised to $w_{ij}$ equals one. Splitting
integer bases by common divisors reduces this test to the vanishing of
rational exponents on pairwise coprime bases. Equal first integrals alone
cannot establish that one snapshot evolves into the other.

### Collapse and direction

For three vortices, the [self-similarity conditions](https://orbit.dtu.dk/en/publications/self-similar-motion-of-three-point-vortices/)
include $L=\sum_{i<j}w_{ij}=0$, $M=0$ and nonzero signed area for a
nondegenerate contracting triangle. The records call $L$ `harmonic` and
$M$ `virial`. The direction matters. On two independent edges $e$ the
code checks a common generator $v_i-v_j=a e+bJe$. Homogeneity of velocity
under rotation and dilation gives $s^2=1+2a\tau$ for the scale factor.
Negative $a$ gives forward collapse, positive $a$ expansion, and zero $a$
constant size.

For strengths $(3,5,-15/8)$ and positions $(0,0),(8,0),(5,7)$, the area
is 28 and $2a=-105/8584$. Replacing 7 by −7 reverses the dilation.
Replacing 7 by 6 gives $M=195$. With that same height, changing the last
strength to $-40/17$ restores $M=0$ but gives $L=-65/17$.

For the sign reversal experiment set $s=33554334$ and use
$(0,0),(8s,0),(5s+1,7s)$ with the original strengths. Cancellation leaves
$M=-15$. Rounding the distance operations, the weighted terms and each
left-to-right addition to binary64 gives $128$.

### Regular polygons

In the rotating frame the regular ring has radius $R$, common strength $g$
and angular speed $\Omega=g(N-1)/(2R^2)$. At one vertex, terms in
$\sum_q 1/(1-q)$ from inverse pairs of nonidentity $N$th roots add to one.
The root $-1$, when present, adds half. Rotational symmetry gives the same
angular speed and zero radial velocity at every vertex.

Write a small displacement in each vertex's local radial and tangential
basis as a complex number $u_j$. Linearizing the inverse conjugate in
Biot–Savart couples mode $m$ to the conjugate of mode $N-m$. Its coupling
coefficient in units $g/R^2$ is
$A_m=\sum_q(1-q^{m+1})/(1-q)^2$.
The geometric sum for nonidentity roots gives $A_0=(N-1)/2$ and
$A_m-A_{m-1}=m-1-A_0$ for $1\le m<N$.
The diagonal terms of the two-mode system are $\mp i\Omega$ and the
off-diagonal terms are $\mp i g A_m/R^2$. Squaring gives

$$
\lambda_m^2=(g A_m/R^2)^2-\Omega^2
=\frac{g^2}{4R^4} D_m(D_m-2(N-1)),\qquad D_m=m(N-m).
$$

The code checks this identity against the recurrence. It omits the uniform
mode $m=0$. Since $\max D_m=\lfloor N^2/4\rfloor$, modes are oscillatory
for $2\le N\le6$, marginal at $N=7$ and include exponential growth for
$N\ge8$. At seven the extra zero modes allow secular growth in the
linearization. See [Thomson’s heptagon](https://www.sciencedirect.com/science/article/abs/pii/S016727890800081X)
for the distinction between linear and nonlinear questions. Squared
eigenvalues are rational. Individual eigenvalues and vertex coordinates
can be irrational.

## Periodic MAC decomposition

[The grid](../src/mac.py) uses unit spacing with row-major indexing.
Each site labels a cell, its left and bottom face velocities $(u,v)$, and
its lower-left vertex. With forward and backward differences $\delta^+$
and $\delta^-$, use

$$
D(u,v)=\delta_x^+u+\delta_y^+v,\qquad
C(u,v)=\delta_x^-v-\delta_y^-u,
$$

$$
G\phi=(\delta_x^-\phi,\delta_y^-\phi),\qquad
B\psi=(-\delta_y^+\psi,\delta_x^+\psi).
$$

Both $DG$ and $CB$ are the five-point Laplacian. Pin potential zero at site
zero in each solve, then check every equation including the removed one.
The harmonic component $h$ consists of the two face means. Check
$(u,v)=G\phi+B\psi+h$, the differential subspaces and all three pairwise
inner products by direct summation. Dense elimination costs cubic time
in the number of sites. The solver is for small exact examples.

A rectangle $[x,y,w,h]$ encloses $w$ by $h$ consecutive vertex sites,
wrapping through seams. Internal edges cancel, so its counterclockwise
boundary sum equals the sum of $C$. A pressure gradient telescopes around
the same loop. This Kelvin-type check covers a pressure update on a fixed
loop. Material-loop advection is outside its scope.

In the 2×2 example $b=2^{50}$, $u=(-b,b+1,0,0)$ and
$v=(0,b,0,-b)$. The pressure is $(0,b+3/8,1/8,1/4)$. The exact projected
divergence vanishes. The identical elimination order in binary64 gives
$(-1/4,1/2,0,-1/4)$ for the residual divergence.

## Lift, viscous balance and inviscid stability

[The flow module](../src/flows.py) uses the Milne–Thomson cylinder solution
for a uniform stream along $+x$, a centered doublet and circulation
$\Gamma=2\pi\kappa$ positive counterclockwise. At radius $R$ the normal
velocity vanishes and the tangent velocity is $\kappa/R-2U\sin\theta$.
Bernoulli pressure relative to infinity is $\rho(U^2-|v|^2)/2$.
The angular mean uses four axis points and eight sign changes and
permutations of $(3/5,4/5)$. Symmetry and the mixed fourth moment $1/8$
make this rule exact through total degree five. Integration of the pressure
traction gives the Kutta–Joukowski force per span $(0,-\rho U\Gamma)$.
The stored boundary rows contain $x,y,v_n,v_t,p-p_\infty$.
See [Potential flows](https://open.oregonstate.education/intermediate-fluid-mechanics/chapter/potential-flows/)
for the underlying superposition.

Write $G=-dp/dx$ and take $d=1$ for a plane slit and $d=2$ for a pipe.
The profile $U(r)=G(R^2-r^2)/(2d\mu)$ satisfies
$\mu(U''+(d-1)U'/r)+G=0$. Polynomial differentiation verifies every
coefficient, center symmetry, no slip and $\mu U'(R)=-GR/d$.
The cross-section mean uses density $d r^{d-1}/R^d$ over $0\le r\le R$.

For inviscid parallel flow between impermeable walls,
[Rayleigh’s necessary condition](https://web.mit.edu/fluids-modules/www/instability/5-3Rayleigh.pdf)
requires a change of sign of $U''$ for a growing normal mode.
Polynomial coefficients are in ascending powers. Sturm variations count
distinct interior roots, using one-sided limits at the walls. Applying the
same count to successive polynomial gcds lowers multiplicities one at a
time. The alternating sum counts odd multiplicities. Linear profiles are
handled separately by the zero curvature polynomial, for which the
homogeneous mode equation with zero wall data excludes growth.
These checks say nothing about viscous instability or transient growth.

## Fixed-width arithmetic

One integer unit can represent any common fixed-point scale. If positions
are multiplied by $S$ and strengths by $T$, multiply each native velocity
ratio by $S/T$ to recover physical input units in scaled time.
The [pair kernel](../csrc/fluid.h) returns $(-g\,dy,g\,dx,dx^2+dy^2)$,
with displacement from source to target. The last component is a common
denominator. Coordinates have magnitude at most $2^{30}-1$ so both
differences have magnitude less than $2^{31}$. Each product and the sum
of squares fit signed 64 bits. Coincident points are rejected.

Grid inputs span the full signed 32-bit range. All differences are widened.
Divergence and unit-loop circulation have magnitude below $2^{33}$.
A direct rectangle sum contains at most $w+h\le wh+1\le2^{31}$
differences of magnitude below $2^{32}$. This bound also covers partial
sums. The C verifiers recompute candidate output arrays independently.
The Python oracle uses unbounded integers, and tests also reconstruct
rational velocities and scaled MAC fields.
