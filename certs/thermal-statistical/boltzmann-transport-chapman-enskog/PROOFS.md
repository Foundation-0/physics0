# Derivations and scope

## Quadrature and polynomial equilibrium

Write $s=c_s^2=1/3$ and $d_i=c_i\cdot u$. The stencils contain the origin
and signed coordinate axes. D2Q9 and D3Q19 also contain every vector with
two nonzero entries $\pm1$. Weights in each column apply per direction.

| Stencil | Origin | Axis | Two nonzero entries |
| --- | ---: | ---: | ---: |
| D1Q3 | 2/3 | 1/6 | — |
| D2Q9 | 4/9 | 1/9 | 1/36 |
| D3Q19 | 1/3 | 1/18 | 1/36 |
| D2Q5 | 1/3 | 1/6 | — |

For each ordered index tuple, the verifier compares the weighted monomial
with the sum over Gaussian pairings. The empty product gives 1, odd ranks
give 0 and each pair contributes $s\delta_{ab}$. Rank four has three
pairings. All components through rank four agree on the first three
stencils. D2Q5 has $c_xc_y=0$ everywhere. Any axis-only support therefore
fails the mixed fourth moment for every choice of weights and positive $s$.
On the unit square lattice a diagonal must carry positive weight.

The equilibrium can be written in two equivalent forms,

$$
\frac{E_i}{\rho w_i} =
1+\frac{d_i}{s}+\frac{d_i^2}{2s^2}-\frac{|u|^2}{2s}
=\frac{(1+3d_i)^2+1-3|u|^2}{2}.
$$

Contracting the first expression with $1,c_a,c_ac_b$ gives
$\rho,\rho u_a,\rho(s\delta_{ab}+u_a u_b)$. In the last contraction,
one fourth-order pairing cancels the $|u|^2$ term and the other two give
$u_a u_b$. The verifier checks each coefficient of each output polynomial
individually, then uses the second expression on a rational grid. For any
input $f$ with these mass and momentum values, the collision
$f^+=f+(E-f)/\tau$ preserves them by linearity. The **equilibrium** flux
is prescribed. The nonequilibrium stress generally relaxes.

For $\rho>0$ the completed square shows exactly when a population is
negative, namely $3|u|^2>1+(1+3d_i)^2$. Thus $|u|^2\le1/3$ suffices for
nonnegativity. For axial speed $a$, the moving factors with nonzero
projection are $1\pm3a+3a^2>0$, while the others are $1-3a^2/2$.
The exact axial threshold in squared speed is $2/3$. The rational
speeds $4/5$ and $5/6$ straddle it. On D3Q19, $u=(a,a,a)$ gives factor
$1-3a$ at $-e_x$. The verifier tests $3/10$, $1/3$ and $3/8$.
Across all grid cases, 129 equilibria are strictly positive, 24 have
minimum zero and 1,044 have a negative entry.

## Binary entropy production

The four- and six-velocity sets are the signed coordinate axes in two and
three dimensions. Grouping unordered incoming pairs by particle number,
momentum and energy finds every distinct elastic exchange. There is one
exchange in two dimensions and three in the [Broadwell six-velocity
gas](https://doi.org/10.1063/1.1711368). Reversing a channel leaves its
entropy production unchanged. In the axial reduction the middle bin stores
a per-direction transverse population. Its two occurrences in a collision
lift to two opposite **unit** velocities. This preserves their kinetic
energy even though both projections vanish. The two equivalent transverse
channels in three dimensions have the same sign.

For positive pair products $A=f_i f_j$ and $B=f_k f_l$, integration of
$1/x$ between the endpoints gives

$$
-\frac{(B-A)^2}{\min(A,B)}
\le -(B-A)\log(B/A)
\le -\frac{(B-A)^2}{\max(A,B)}.
$$

Both bounds are strictly negative away from $A=B$. At equality both
are zero. Positive channel rates preserve this sign, so zero total
production requires balance in every active channel. This is an
instantaneous production inequality.

## BGK entropy

Take $H(f)=\sum_i f_i\log(f_i/w_i)$. At $E_i=w_i t^{c_{ix}}$ with
$t>0$, the derivative $1+\log(E_i/w_i)$ is affine in velocity. Its
contraction with any mass- and momentum-preserving perturbation vanishes.
Strict convexity makes $E$ the unique minimizer at those moments. For
$0<\omega\le1$, convexity gives

$$
H((1-\omega)f+\omega E)\le (1-\omega)H(f)+\omega H(E)\le H(f).
$$

The decrease is strict for $f\ne E$. The verifier encloses the actual
difference for three stencils, three tilts, three perturbations and three
rates. For $z=(x-1)/(x+1)$ it sums $2\sum_{j=0}^{11} z^{2j+1}/(2j+1)$.
The absolute remainder for $\log x$ is at most
$2|z|^{25}/(25(1-z^2))$ by a geometric tail. Using $E$ as the reference
cancels the affine term in the difference.

The quadratic equilibrium need not minimize this entropy. In D1Q3 order
$(0,-1,1)$ take $\rho=1$, $u=1/3$, $E=(5/9,1/18,7/18)$ and
$f=E+(2,-1,-1)/1000$. A unit-rate step sends $f$ to $E$. Along
$f+a(-2,1,1)$ the derivative of $H$ starts at
$\log(16 f_- f_+/f_0^2)=\log(6856324/6295081)>0$ and increases.
Rational log intervals independently confirm $H(E)>H(f)$.
See [Yong and Luo](https://doi.org/10.1103/PhysRevE.67.051105) for the
broader obstruction for polynomial equilibria.

## Shear, stability and higher orders

Take $\tau>0$ in time steps and $\Delta t>0$. Linearize at unit density
and zero velocity. For unit transverse momentum, derivative variable $z$
along $x$ and time exponent $\sigma(z)$, the streamed BGK equation is

$$
[1+\tau(\exp(\Delta t(c_{ix}z+\sigma))-1)]g_i
=3w_i c_{iy},\qquad \sum_i c_{iy}g_i=1.
$$

The constant term is $g_i^{(0)}=3w_i c_{iy}$. At first order
$g_i^{(1)}=-\tau\Delta t c_{ix}g_i^{(0)}$. At second order the
transverse momentum of the correction vanishes exactly when
$\sigma_2+\Delta t(1/2-\tau)\sum_i3w_i c_{iy}^2c_{ix}^2=0$.
The $1/2$ comes from the exponential. Fourth-order quadrature gives
$\nu=\sigma_2=(\tau-1/2)\Delta t/3$. In Fourier variables $z=ik$,
so positive viscosity damps long waves.

For D2Q9 and D3Q19, [ce_series.py](ce_series.py) solves this equation as a
polynomial identity in $\tau$ at $\Delta t=1$. Reflection symmetry gives
an even series,

$$
\sigma(z)=\frac{\tau-1/2}{3}z^2+
\frac{\tau(\tau-1)(\tau-1/2)}{9}z^4+O(z^6).
$$

This describes linear shear only. The fourth-order term measures the
error of retaining diffusion alone. A full Burnett closure includes
other modes and nonlinear terms. In particular $c_x^6=c_x^2$ on these
stencils, so the axial sixth moment is $1/3$ instead of the Maxwellian
$15s^3=5/9$.

On an even periodic D2Q9 lattice take a perturbation proportional to
$(-1)^{x+y}c_{ix}c_{iy}$. Its mass and momentum vanish, and its nonzero
directions preserve parity on streaming. The exact amplitude multiplier
is $r=1-1/\tau$. Since $r^2-1=(1-2\tau)/\tau^2$, the mode grows
geometrically below $1/2$, alternates at fixed magnitude at $1/2$, and
decays above $1/2$. This mode test gives no global nonlinear stability
guarantee. The collision is undefined at $\tau=0$.

## Monatomic transport

[sonine.py](sonine.py) uses unit thermal variance and projects onto shear
$A=v_xv_y$ and heat $B=v_x(|v|^2-5)/2$. Gaussian contractions give squared
norms $N_A=1$, $N_B=5/2$ and orthogonality to the five conserved fields.
Write a pair as $G\pm r$ and let $T=r'r'^{\mathsf T}-rr^{\mathsf T}$.
Elasticity makes $T$ traceless. The changes of the pair sums are
$2T_{xy}$ and $2(TG)_x$.

Assume a rotationally invariant collision kernel independent of center
velocity, with a finite positive transport bracket. The Maxwellian pair
law makes $G$ independent of relative motion with covariance $I/2$.
The isotropic covariance of the symmetric tensor $T$ has two scalar
coefficients. Zero trace fixes their ratio. In units where
$\langle T_{xy}^2\rangle=1$,

$$
\langle T_{ij}T_{kl}\rangle =
\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk}
-\tfrac23\delta_{ij}\delta_{kl}.
$$

Squaring and averaging the pair jumps gives brackets $D_A=4$,
$D_B=20/3$ in common units. The projected heat-to-shear rate ratio is
$(D_B/N_B)/(D_A/N_A)=2/3$. The transport coefficient in each projected
mode is proportional to its squared norm divided by its decay rate.
With $R=k_B/m$, this gives $\kappa/(R\mu)=(5/2)/(2/3)=15/4$.
Since $c_p=5R/2$, the Prandtl number $\mu c_p/\kappa$ is $2/3$.
This is exact for Maxwell molecules and is the first Sonine approximation
for hard spheres, as discussed in [Hosseini and Karlin, Eqs. 192–195](https://doi.org/10.1016/j.physrep.2023.07.003).

Single-rate thermal BGK sets the rate ratio to one. Matching $\mu$
then gives only $2/3$ of the target conductivity. Changing the common
relaxation time cannot fix the ratio. ES-BGK and Shakhov models modify
the relative relaxation of the modes. The thermal calculation concerns
a continuous gas. The isothermal lattices above have no independent
temperature field.

For velocity gradient $G$ in three dimensions, the first-order
monatomic stress is
$\Pi^{(1)}=-\mu(G+G^{\mathsf T}-2\operatorname{tr}(G)I/3)$.
Its trace is identically zero. Testing the nine basis matrices covers
the whole linear map. This is the deviatoric stress used in the Grad
13-moment description, with zero monatomic bulk viscosity.

## Knudsen convention

The bins below use $\mathrm{Kn}=\lambda/L$ for positive lengths. They are
regime conventions. A Chapman–Enskog expansion orders corrections in
powers of Kn. When Kn reaches order one, this ordering alone gives no
small remainder estimate.

| Regime | Kn |
| --- | --- |
| Continuum | $0<\mathrm{Kn}\le 1/100$ |
| Slip | $1/100<\mathrm{Kn}\le 1/10$ |
| Transition | $1/10<\mathrm{Kn}\le 10$ |
| Free molecular | $10<\mathrm{Kn}$ |
