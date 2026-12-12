# Exact identities and their domains

All radii and masses are positive. The algebra works for arbitrary positive
rational inputs within each stated domain. The inequalities use the signs of
explicit factors. Square roots enter only through their squares or a choice
of positive branch.

## The horizon and the interior

In Schwarzschild coordinates the radial metric is
$\operatorname{diag}(-f,1/f)$ with $f=1-2M/r$. For $f\ne0$ its determinant
is $-1$. The two diagonal entries have opposite signs. The angular metric is
positive definite away from the polar coordinate axes, so the signature is
$(-,+,+,+)$ and the full determinant is $-r^4\sin^2\theta$.

Substituting $dt=dv-dr/f$ off the horizon cancels the $dr^2$ terms. The
result extends smoothly to every $r>0$ in ingoing Eddington–Finkelstein
coordinates,

$$
ds^2=-f\,dv^2+2\,dv\,dr+r^2d\Omega^2,\qquad
g_{(v,r)}=\begin{pmatrix}-f&1\\1&0\end{pmatrix},\qquad
g^{(v,r)}=\begin{pmatrix}0&1\\1&f\end{pmatrix}.
$$

The radial determinant stays $-1$ at $r=2M$. Ingoing Gullstrand–Painlevé
time satisfies $dv=d\tau+dr/(1+\beta)$ with $\beta=\sqrt{2M/r}$.
The new radial block has entries $(-f,\beta,1)$ in the order
$\tau\tau,\tau r,rr$. Clearing the denominators reduces both transformed
radial and mixed residuals to $1-f-\beta^2=0$. Its determinant is also $-1$.

[geometry.py](geometry.py) constructs the Riemann tensor from the first
and second metric derivatives in the ingoing chart, checks all Ricci
components and raises all four indices for the contraction. Spherical
symmetry permits evaluation at the equator. Differentiation retains
$\partial_\theta^2g_{\phi\phi}=-2r^2$ there. Independently the radial,
mixed and angular sectional curvatures give

$$
K=(f'')^2+4(f'/r)^2+4((1-f)/r^2)^2
  =\frac{48M^2}{r^6},\qquad K(2M)=\frac{3}{4M^4}.
$$

For $n>1$, $g_{rr}(2M(1\pm1/n))=1\pm n$ in Schwarzschild coordinates,
while $K(2M/n)=n^6K(2M)$. The function `singularity_witnesses` constructs
points inside any positive rational tolerance exceeding any prescribed
positive bound in magnitude. Smooth invertibility of the ingoing metric
establishes horizon regularity. The divergence of $K$ at the centre is
invariant.

The static Killing vector has norm $-f$. To constrain **all** causal
directions, orient time in the ingoing black-hole patch using the unit
future vector $U=\partial_v+(f-1)\partial_r/2$. The outward unit spatial
vector $S=\partial_v+(f+1)\partial_r/2$ is orthogonal to $U$.
Write a nonzero future causal tangent as $A U+B S+W$ with angular $W$.
Then $A>0$ and $B^2+\|W\|^2\le A^2$, so

$$
\frac{\dot r}{A}=\frac{f-1}{2}+\frac{B}{A}\frac{f+1}{2}
\le\frac{f-1+|f+1|}{2}=\max(-1,f).
$$

Inside, $f<0$ forces $\dot r<0$. At the horizon equality requires the
outgoing null generator. The time orientation matters for this claim.

## Killing integrals

Dots denote proper time for unit-mass timelike geodesics and an affine
parameter for null geodesics. In the equatorial plane $\partial_v$ and
$\partial_\phi$ are Killing fields. Their conserved quantities are

$$
E=f\dot v-\dot r,\qquad L=r^2\dot\phi .
$$

Away from the horizon $E=f\dot t$. The ingoing geodesic equation gives

$$
\ddot v=-M\dot v^2/r^2+r\dot\phi^2,\qquad
\ddot r=f\ddot v+2M\dot v\dot r/r^2,\qquad
\ddot\phi=-2\dot r\dot\phi/r .
$$

[identities.py](identities.py) differentiates $E$, $L$ and the tangent
norm along this flow. All three derivatives vanish identically.
[verify.py](verify.py) independently constructs the accelerations from
the metric connection on each trajectory record. Eliminating $\dot v$
using $g(\dot x,\dot x)=-\kappa$ gives
$E^2-\dot r^2=f(\kappa+J/r^2)$, where $J=L^2$.
The connection also gives $2\ddot r=-V'$ at turning points without
dividing by $\dot r$.

## Timelike circularity and stability

At fixed $J$ the derivatives satisfy

$$
r^4 V'=2(\kappa Mr^2-(r-3M)J),\qquad
r^5 V''=-4\kappa Mr^2+6(r-4M)J.
$$

For $\kappa=1$ the first expression is strictly positive for $r\le3M$
and $J\ge0$. Below $3M$ the formal solution is negative. At $3M$ the
coefficient of $J$ vanishes and the intercept is positive. Above $3M$ the
unique solution in $J$ and the two squared invariants are

$$
J=\frac{Mr^2}{r-3M},\qquad E^2=V=\frac{(r-2M)^2}{r(r-3M)},\qquad
\Omega^2=\frac{J f^2}{r^4 E^2}=\frac M{r^3}.
$$

Substitution into the fixed-$J$ derivative gives

$$
V''=\frac{2M(r-6M)}{r^3(r-3M)},\qquad
1-E^2=\frac{M(r-4M)}{r(r-3M)} .
$$

Both denominators are positive. Linearising $2\ddot r=-V'$ gives a
restoring acceleration for $r>6M$ and an unstable one for $3M<r<6M$.
At $4M$ the orbit has $J=16M^2$ and unit energy. At $6M$ the circular
family has its unique simultaneous zero of $V'$ and $V''$. Here
$V'''=1/(324M^3)>0$ and, with $J=12M^2$ held fixed,

$$
\frac89-V(r)=-\frac{(r-6M)^3}{9r^3}.
$$

Thus the ISCO is a stationary inflection. With $E=\sqrt{8/9}$,
$(1-E)(1+E)=1/9$. Squaring rational bounds gives
$0.05719<1-E<0.05720$, or about $5.72\%$.

For a circular radius $x$ with $3M<x<4M$, keep $J=J(x)$ fixed. At any
trial radius $r>0$,

$$
E(x)^2-V(r)=
\frac{M(r-x)^2((4M-x)r+2Mx)}{x(x-3M)r^3}.
$$

The bracket is positive, so the only zero is at $x$. Giving the orbit
any nonzero radial rate at $x$ while fixing $L$ raises $E^2$ by the
square of that rate. There is then no further turning point. An outward
kick escapes to infinity and an inward kick crosses the future horizon.

## Photon capture

For $\kappa=0$ and $J>0$, $r^4V'=-2J(r-3M)$. The only stationary radius
is $3M$, with $V''=-2J/(81M^4)<0$. The global maximum follows from

$$
V(3M)-V(r)=\frac{J(r-3M)^2(r+6M)}{27M^2r^3}.
$$

For an incoming ray from infinity with $E^2>0$ set $b^2=J/E^2$. Then

$$
27M^2(E^2-V(3M))=E^2(27M^2-b^2).
$$

Positive sign means capture, equality gives the critical asymptote and
negative sign gives an exterior turning point. Radial rays with $J=0$
are captured and have no isolated potential maximum.

## Static clocks and weak-field coefficients

A static observer at $r>2M$ measures frequency proportional to $E/\sqrt f$.
Consequently $(1+z)^2=f(r_{\rm obs})/f(r_{\rm em})$ exactly. The other
observables below retain only their stated perturbative order.

For $L\ne0$ put $u=1/r$. The radial dynamics give the Binet equation

$$
\frac{d^2u}{d\phi^2}+u=\frac{\kappa M}{J}+3Mu^2.
$$

- For light, perturbing $u_0=\sin\phi/b$ gives the particular solution
  $M(1+\cos^2\phi)/b^2$. The two endpoint shifts sum to $4M/b$, twice
  the Newtonian bending $2M/b$.
- For timelike motion, $u_0=(1+e\cos\phi)/p$ with $p=a(1-e^2)$ gives a
  resonant forcing $6Me\cos\phi/p^2$. The secular term
  $3Me\phi\sin\phi/p^2$ gives the 1PN advance
  $\Delta\phi/(2\pi)=3M/p$.

The sign convention for $V$ here agrees with the potential energy in
[Rosa, equations 89–94](https://sisu.ut.ee/wp-content/uploads/sites/476/lecture_notes_5.pdf#page=12).
The radial kinetic function used in equation 89 has the opposite second
derivative.

For the one-way Shapiro delay use isotropic radius $\rho$ and
$s=M/(2\rho)$. The optical index $(1+s)^3/(1-s)$ has linear term
$4s=2M/\rho$. Integrating along the unperturbed segment gives the
[first-order time transfer term, equation 60](https://arxiv.org/pdf/0803.0277#page=11)
with $\gamma=1$,

$$
\Delta t^{(1)}=2M\log\frac{r_A+r_B+R}{r_A+r_B-R}.
$$

Here $r_A,r_B$ are isotropic endpoint distances and $R=x+y$ is the
Euclidean separation along the line, with closest approach between the
endpoints. The data use rational right triangles
$r_A^2=b^2+x^2,\ r_B^2=b^2+y^2$. The logarithm's argument equals
$(r_A+x)(r_B+y)/b^2$. These are exact rational comparisons of the
coefficient and argument. Higher orders and the numerical value of the
logarithm lie outside the certificate.
