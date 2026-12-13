# Fully developed axial flow

Take a steady velocity $u(x)$ along the pipe or channel axis $s$ and a
pressure $p_0-Gs$. The transverse coordinate $x$ is $y$ in a slit and $r$
in a circular section. With zero transverse velocity, both divergence and
convective acceleration vanish. The same profiles solve the incompressible
Stokes and Navier–Stokes equations. Use unit axial length, unit slit width
and constant viscosity $\mu>0$.

Use $m(x)=1$ for the slit and $m(x)=2x$ for radial sections. All radial
areas, perimeter weights, fluxes, forces and powers below are divided by
$\pi$. The interval $[a,b]$ runs from the lower wall or axis to the upper
or outer wall. A prime denotes differentiation in $x$.

$$
(\mu m u')' + Gm = 0, \qquad
Q=\int_a^b m u\,dx, \qquad
\Phi=\mu\int_a^b m (u')^2\,dx .
$$

Signed fluid tractions on the walls are $\tau_a=\mu u'(a)$ and
$\tau_b=-\mu u'(b)$. The axis has zero perimeter weight. Integrating
the momentum equation, then multiplying by $u$ and integrating by parts,
gives

$$
m(a)\tau_a+m(b)\tau_b=G\int_a^b m\,dx, \qquad
GQ+P_{\rm wall}=\Phi, \qquad P_{\rm wall}=-m(b)\tau_b U.
$$

The outer wall moves with speed $U$. The inner wall, when present, is
stationary. Fixed walls give $GQ=\Phi$. In pure planar Couette flow the
wall supplies the entire power $\mu U^2/H$.

## Slit, shear reversal and pipe

For $0\le y\le H$ the slit solutions satisfy

$$
u(y)=\frac{G}{2\mu}y(H-y)+\frac{U}{H}y, \qquad
Q=\frac{GH^3}{12\mu}+\frac{UH}{2}, \qquad
\Phi=\frac{G^2H^3}{12\mu}+\frac{\mu U^2}{H}.
$$

The two tractions $GH/2\pm\mu U/H$ sum to $GH$.
For $G<0<U$, put $U_c=-GH^2/(2\mu)>0$ and $q=U/U_c$. Then

$$
\tau_a=\frac{\mu}{H}(U-U_c), \qquad
u(y)=U_c\frac{y}{H}\left(q-1+\frac{y}{H}\right).
$$

For $q<1$ the velocity is negative precisely on $0<y<H(1-q)$.
At $q=1$ the lower-wall zero is double. For $q>1$ the slope at that
wall is positive. The net flux vanishes at $q=1/3$, so a positive net
flux can coexist with local backflow. The records probe both thresholds,
including $1\pm 1/4096$ around shear reversal.

For $0\le r\le R$ the pipe solution is regular at the axis, with
$u'(0)=0$. Its normalized balance is

$$
u(r)=\frac{G}{4\mu}(R^2-r^2), \qquad Q=\frac{GR^4}{8\mu},
\qquad 2R\tau_b=GR^2.
$$

The radial Laplacian has the continuous limit $2u''(0)$ there.

## Annular section

For $0<a<b$, define $L=\log(b/a)$, $z=\log(r/a)$, $K=G/(4\mu)$,
$S=b^2-a^2$ and $C=U+KS$. Integrating the radial equation gives

$$
u(r)=K(a^2-r^2)+Cz/L, \qquad
Q=K(b^4-a^4)/2+b^2 U-CS/(2L).
$$

The no-slip conditions follow from $z(a)=0$ and $z(b)=L$.
The tractions are $-Ga/2+\mu C/(aL)$ and $Gb/2-\mu C/(bL)$.
Their logarithmic contributions cancel after multiplication by $2a$ and
$2b$. The normalized dissipation is

$$
\Phi=GK(b^4-a^4)/2 + \big(2\mu U^2-GKS^2/2\big)/L.
$$

In general the logarithm cannot be replaced by a rational number. Each
annular traction, flux or power is a pair of rational strings $[c,d]$
representing $c+d/L$. Verification proves equality coefficient by
coefficient with $L$ formal and nonzero. Substitution of the actual
positive logarithm preserves each identity. The cases include $C=0$,
which gives a purely rational quadratic profile, and the thin annulus
$b/a=4097/4096$.

## Certificate checks

In each row, `profile` lists coefficients in the basis $(1,x,x^2)$ or,
for annuli, $(1,r^2,z/L)$. The generator evaluates closed forms. The
checker reads the supplied coefficients and works with sparse monomials
$x^i z^j L^k$ over rational numbers. It uses $z'=1/x$ for radial terms.
For $i=-1$ a primitive of $x^i z^j$ is $z^{j+1}/(j+1)$. Otherwise,
integration by parts lowers $j$ until it reaches zero. The checker
differentiates every primitive before evaluating its endpoint difference.

The momentum check compares every coefficient, including the axis
regularity condition for pipes. Separate checks enforce both boundary
conditions, signed tractions, integrated load, flux, power and viscous
dissipation. The power residual vanishes exactly. The boundary conditions
fix a unique profile since a homogeneous solution is affine in a slit,
constant in a regular pipe and affine in $\log r$ on an annulus.
