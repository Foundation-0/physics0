# Discrete flux, energy and the Courant limit

## Degrees of freedom and units

`YeeGrid` assumes a rectangular grid, constant spacing along each axis, unit
permittivity and permeability, and no sources. Store $E_a$ along each edge
parallel to axis $a$, and $H_a=B_a$ on each face normal to $a$. The tuple
$(a,i,j,k)$ gives the axis and the lower corner of the edge or face. The
component axis varies slowest and $k$ varies fastest.

For periodic boundaries, identify opposite nodes. For a perfect electric
conductor (PEC), remove tangential electric edges and normal magnetic faces
on each wall, assigning them zero value. This selects the zero trapped normal
flux case. On a box of $N_x$ by $N_y$ by $N_z$ cells, for example, the free
$x$ components have the following index ranges.

| Component | $i$ | $j$ | $k$ |
|---|---|---|---|
| $E_x$ | $0,\dots,N_x-1$ | $1,\dots,N_y-1$ | $1,\dots,N_z-1$ |
| $H_x$ | $1,\dots,N_x-1$ | $0,\dots,N_y-1$ | $0,\dots,N_z-1$ |

For a cyclic permutation $(a,b,c)$ of the axes, write $D_a^+$ for the forward
difference divided by the spacing $h_a$. The face curl and cell divergence are

$$
(CE)_a=D_b^+E_c-D_c^+E_b,\qquad DH=\sum_a D_a^+H_a.
$$

In $DC$, mixed differences cancel in pairs. The normal curl on an omitted
wall face is also zero because all four tangential edges vanish. The method
`complex_residual()` multiplies every divergence row by the sparse curl and
reports the largest absolute coefficient. This checks the identity for all
edge fields on the given mesh. Cell divergence times the cell volume is
the net outward flux.

## Leapfrog and the integrated Poynting balance

Use $H_-=H^{n-1/2}$ and $H_+=H^{n+1/2}$. One step with $d=\Delta t$ gives

$$
H_+=H_- -d CE^n,\qquad E^{n+1}=E^n+d C^\top H_+.
$$

The transpose supplies the backward differences on the dual lattice.
Summation by parts has no surface term on either boundary model. The first
update preserves $DH$ cell by cell. If the initial field contains magnetic
charge, the charge persists. The magnetic perturbation in `yee-monopole`
changes one face by one unit and gives adjacent cells opposite charges.

With the common cell volume divided out, define

$$
W_n=\tfrac12\big(\lVert E^n\rVert^2+\langle H_-,H_+\rangle\big).
$$

Writing $H_{++}=H^{n+3/2}$, the cancellation is exact.

$$
\begin{aligned}
2(W_{n+1}-W_n)
 &=\langle E^{n+1}+E^n,E^{n+1}-E^n\rangle
   +\langle H_+,H_{++}-H_-\rangle \\
 &=d\langle E^{n+1}+E^n,C^\top H_+\rangle
   -d\langle H_+,C(E^{n+1}+E^n)\rangle=0 .
\end{aligned}
$$

The mixed product matters. Completing the square yields
$2W_n=\lVert E^n\rVert^2-d^2\lVert CE^n\rVert^2/4+
\lVert H_- - d CE^n/2\rVert^2$.
Conservation alone therefore gives no bound when this form loses positivity.

## Courant polynomial

The CFL calculation accepts a positive wave speed $c$. For Fourier phase
$\theta_a$ per cell, the forward difference symbol is
$(\exp(i\theta_a)-1)/h_a$. The squared singular value of the curl on either
transverse polarization is the sum of squared moduli of those symbols. The
longitudinal kernel is stationary. Eliminating the magnetic field gives the
transverse characteristic polynomial

$$
p(z)=z^2-(2-4u)z+1,\quad
u=(c d)^2\sum_a\frac{\sin^2(\theta_a/2)}{h_a^2}
\le (c d)^2\sum_a h_a^{-2}=S^2 .
$$

The bound is attained by alternating signs on a periodic grid with even
extents in all active directions. It gives the usual mesh-independent
spectral threshold $S\le 1$. A particular finite grid may omit this mode.
For $0<u<1$, the discriminant $16u(u-1)$ is negative and the conjugate
roots have product one. For $u>1$, one real root has modulus above one.
At $u=1$ the double root $-1$ permits linear growth, so equality requires
care when interpreting stability as uniform boundedness.

The witnesses start with zero magnetic field and unit transverse electric
amplitude, hence $q_{-1}=q_0=1$ and
$q_{n+1}=(2-4S^2)q_n-q_{n-1}$. The tests also compare this recurrence
against the full checkerboard stencil in one, two and three active axes.

| $S$ | $q_{128}$ | Interpretation |
|---|---:|---|
| $999/1000$ | $-19.641391\ldots$ | Oscillatory |
| $1$ | $257$ | $q_n=(-1)^n(2n+1)$ |
| $1001/1000$ | $1095080.865591\ldots$ | Exponential growth |

The squared Courant number, polynomial coefficients and amplitudes use
exact fractions. The selected inverse spacings $(1)$, $(3,4)$ and $(1,2,2)$
have rational norms $1,5,3$, respectively.

## Replaying the records

The conservation fixtures use $h=(1,1/2,1/2)$ and $d=333/1000$.
For zero-based edge index $j$, define
$f_r(j)=(((j+r)^2+3j)\bmod 17)-8$. Set $E^0=f_1$ and
$H^{-1/2}=Cf_7$. The perturbed case then adds one to the first face.
After $N$ updates the two moments are the sums of $E^N$ and $H^{N-1/2}$
weighted by their one-based indices. The last energy needs one further
magnetic half step. The divergence residual is the maximum absolute change
in any cell through that evaluation. The energy residual is the maximum
absolute change from $W_0$ through $W_N$.

The $2\times2\times2$ comparison includes the alternating mode at
$S=999/1000$. Binary32 and binary64 start from the same exactly representable
integer data as the reference. Round the time step, each product, each
running sum and each field update to the selected precision. The code
converts the resulting states back to exact fractions to evaluate divergence
and energy. This isolates update error from diagnostic summation error.
Each run uses its own initial mixed-time energy. The floating residuals are
stored as binary64 hexadecimal strings after measurement.

| Arithmetic | Maximum change in divergence | Maximum change in energy |
|---|---:|---:|
| Exact rational | 0 | 0 |
| Binary32 | $5.7220\times10^{-4}$ | $1.7438\times10^{-2}$ |
| Binary64 | $8.7397\times10^{-13}$ | $4.1257\times10^{-11}$ |

These values describe 32 steps in a specific arithmetic order. Other initial
states, reduction orders and fused operations can produce different drift.
