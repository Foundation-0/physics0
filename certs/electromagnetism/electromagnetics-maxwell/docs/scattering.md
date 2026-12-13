# Guide modes and scattering bounds

## Rectangular PEC guide

The cross section has sides $a,b>0$ and the medium is uniform. Separation of
the longitudinal field gives transverse factors with wavenumbers $m\pi/a$
and $n\pi/b$. For TE modes the longitudinal magnetic field has zero normal
derivative. Either index may vanish, while both zero would give no transverse
fields. For TM modes the longitudinal electric field vanishes at the walls,
so both indices must be positive. See the [rectangular guide derivation,
section 6.10](https://publishing.vt.edu/books/70/files/86a4cf25-3740-4635-9c97-e007325804f7.pdf#page=130).

In the records, `kc2`, `k2` and `kz2` represent squared wavenumbers
**divided by** $\pi^2$. For speed $c$, the physical squared cutoff
frequency `fc2` requires no further normalization.

$$
q_c=(m/a)^2+(n/b)^2,\qquad f_c^2=c^2 q_c/4,\qquad
k_z^2/\pi^2 = k^2/\pi^2 - q_c.
$$

The sign on the right distinguishes propagation, cutoff and evanescence.
Ordering $q_c$ orders the physical frequencies because they are nonnegative.
For a rational upper bound $L$, enumerate
$m\le\lfloor\sqrt{a^2 L}\rfloor$, then
$n\le\lfloor\sqrt{b^2(L-(m/a)^2)}\rfloor$. Taking the integer part of
the radicand before the integer square root preserves each bound. Sorting
by $(q_c,\mathrm{family},m,n)$ keeps all degeneracies. The `rank` is a
one-based position in this list. At $a=2,b=1,L=5$ there are 18 modes,
including three propagating and two exactly at cutoff when $k^2/\pi^2=5/4$.

## Power-normalized ports

For incident and outgoing complex amplitudes $x$ and $Sx$, the absorbed
power equals $x^*(I-S^*S)x$. All entries are pairs of rationals.
Reciprocity tests $S_{12}=S_{21}$ with matching port conventions.
Losslessness tests both diagonal entries and the complex cross term of
the Hermitian Gram matrix $G=S^*S$. Passivity requires positive
semidefiniteness of $I-G$. For two ports this is equivalent to

$$
1-G_{11}\ge0,\quad 1-G_{22}\ge0,\quad
(1-G_{11})(1-G_{22})-|G_{12}|^2\ge0.
$$

The splitter with $S_{11}=S_{22}=3i/5$ and
$S_{12}=S_{21}=4/5$ is reciprocal and lossless. Change just $S_{22}$
to $-3i/5$. Each column still has unit norm, but $G_{12}=-24i/25$.
The last minor becomes $-576/625$, and input $(1,i)$ delivers
output power $98/25$ from incident power $2$. The ideal gyrator provides
the converse distinction between reciprocity and losslessness.

## Single spherical channel

Consider one uncoupled electric or magnetic multipole coefficient $z$
of order $\ell\ge1$ in the convention with channel amplitude $1-2z$.
The [partial absorption bound](https://arxiv.org/abs/1603.03513) uses
the same normalization. With $w=2\ell+1$ and cross sections in units of
$2\pi/k^2$, the records give

$$
C_{\rm sca}=w|z|^2,\qquad
C_{\rm abs}=w(\Re z-|z|^2)=w(1/4-|z-1/2|^2).
$$

Passivity restricts $z$ to the closed disk of radius $1/2$ centered at
$1/2$. Thus $C_{\rm sca}\le w$ and $C_{\rm abs}\le w/4$, attained
at $z=1$ and $z=1/2$, respectively. Negative absorption flags the active
examples. These are coefficient bounds. The suite makes no inference about
which materials realize the coefficients or the total over infinitely
many channels.
