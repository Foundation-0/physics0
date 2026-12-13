# Certificate format and physical conventions

Each record is one ASCII line of at most 1024 bytes including LF. Use a
single space between fields. After the lowercase family name, write the
inputs followed by all results in the order below. Integers have no leading
zeros or plus sign. Fractions are reduced, with positive denominator greater
than one. Zero is `0`. Both the absolute numerator and denominator must fit
in 63 bits. The two verifiers reject missing or extra fields.

The input bound in the table applies to the absolute numerator and the
denominator of each input. The integer indices n and N have their own bounds.

| Family | Bound | Inputs | Results |
| --- | ---: | --- | --- |
| splitter | 16 | p q | r t a b ur ui vr vi m00r m00i m01r m01i m11r m11i p0 p1 |
| hom | 64 | R w | T amp dist p20 p11 p02 visibility |
| cavity | 16 | L c1 c2 | g1 g2 product A B C D det trace stable growth |
| jc | 16 | g n delta kappa gamma | disc cooperativity gap strong |
| airy | 10000 | R x | coefficient peak T h lo hi phase_min phase_max fmin fmax |
| fock | 1024 | N n | aa_dag a_dag_a commutator defect |
| squeeze | 16 | s | u v symplectic xvar pvar xp det |
| drift | 10000 | precision R c1 c2 | coefficient trace det a b c d rounded_trace stored_det poly_at_one |

The default Python command also requires the reference inputs exactly once
in their published order. The native `qo_verify_record` function checks one
record with an explicit byte length. The native command exits at the first
invalid line. Its `--batch` test interface instead prints 1 for acceptance
and 0 for rejection on each line.

## Unitary transfer

For a rational parameter x, write
$U(x)=(1-x^2)/(1+x^2)$ and $V(x)=2x/(1+x^2)$. Set
$r=U(p)$, $t=V(p)$ with $|p|\le1$, and $z=a+ib=U(q)+iV(q)$.
The splitter, phased splitter and Mach–Zehnder transfer are

$$
B=\begin{pmatrix}r&t\\-t&r\end{pmatrix},\quad
W=\operatorname{diag}(z,1)B,\qquad M=B^\dagger W.
$$

All three matrices are unitary. Their determinants are 1, z and z.
The record stores the complex first row of W, the three distinct entries
of symmetric M, then both powers for input (1,0). The Cayley parameterization
covers rational points on the circle apart from (−1,0).

## Two photons

Take one photon per input, power reflectivity $R\in[0,1]$, $T=1-R$ and
squared internal-state overlap $w\in[0,1]$. The identical-photon coincidence
amplitude is the permanent of B, $R-T$. Orthogonal photons have baseline
coincidence $D=R^2+T^2$. The [two-photon interference model](https://arxiv.org/abs/1711.00080)
then gives

$$
P_{11}=D-2RTw,\qquad P_{20}=P_{02}=RT(1+w),\qquad V=2RT/D.
$$

Here V is the full dip visibility between w = 0 and w = 1. The observed
fractional decrease at an intermediate overlap is wV. At balance, the
amplitudes can be represented as √2/2. The record needs only their squares.

## Resonator

Use positive length L and signed inverse radii $c_i=1/R_i$, with zero
for a plane mirror. Follow a column ray just after reflection at mirror 1.
In the [unfolded two-mirror construction](https://ocw.mit.edu/courses/6-974-fundamentals-of-photonics-quantum-electronics-spring-2006/e9852c138493233bc2813f683da5b199_gaussian_bem_res.pdf),
free travel and mirror kicks give

$$
P=\begin{pmatrix}1&L\\0&1\end{pmatrix},\quad
Q_i=\begin{pmatrix}1&0\\-2c_i&1\end{pmatrix},\quad M=Q_1 P Q_2 P.
$$

The determinant is 1. With $g_i=1-Lc_i$, the trace is $4g_1g_2-2$.
The flag uses the inclusive interval $0\le g_1g_2\le1$. For unit length,
the pairs (0,0), (2,2), (1,1) and (0,1) represent planar, concentric,
confocal and hemispherical boundaries. At trace ±2, powers stay bounded
only for ±I. Other boundary maps have a nonzero nilpotent part.

The `growth` field is $\max(1,|\operatorname{tr}M|/2)$. For absolute
trace greater than 2 the two roots are real and distinct. The larger
modulus exceeds this bound. Its eigenvector grows exponentially under
repeated propagation.

## Cavity QED

Use $g\ge0$, positive κ and γ, signed detuning Δ, and integer
$0\le n\le1024$. A diagonal change of basis in the
[Jaynes–Cummings doublet](https://arxiv.org/abs/cond-mat/0402216)
moves both square-root ladder factors to one side. The trace-free block
and squared splitting are

$$
H=\begin{pmatrix}\Delta/2&g(n+1)\\g&-\Delta/2\end{pmatrix},\qquad
D=\Delta^2+4g^2(n+1).
$$

The lossless splitting is the nonnegative square root of D, possibly
irrational. On resonance at n = 0 this is 2g. The cooperativity convention
is $C=g^2/(\kappa\gamma)$. For the separate resonant one-excitation
damped block with diagonal entries $-i\kappa/2$ and $-i\gamma/2$,
the squared pole separation is $4g^2-(\kappa-\gamma)^2/4$.
The `strong` flag records whether the signed margin
$4g-|\kappa-\gamma|$ is strictly positive. Equality fails this test.
Peak resolution also depends on linewidths and how the system is probed.

## Airy peak and finesse

Assume identical lossless mirrors, power reflectivity $1/4\le R<1$ and
$x=\sin^2(\phi/2)\in[0,1]$. With $F=4R/(1-R)^2$, the normalized
transmission is $1/(1+Fx)$. Its maximum is one. The half-power point
$h=1/F$ gives phase half-width $\theta=2\arcsin\sqrt h$. F is the
Airy coefficient. Finesse defined by the free spectral range divided by
the full width at half maximum is $\pi/\theta$.

The verifiers bracket $\sqrt h$ between `lo` and `hi` on a grid of
$10^{-6}$. For $0\le y<1$, integrating the derivative of arcsine gives
$y\le\arcsin y\le y/(1-y^2)$. Thus

$$
2\,\mathrm{lo}\le\theta\le 2\,\mathrm{hi}/(1-h).
$$

Dividing the bounds $333/106<\pi<355/113$ by the opposite phase
endpoints encloses finesse. The [analytic tests](../tests/test_physics.py)
check the π bounds using Machin's identity and alternating series.
At high reflectivity the grid limits the relative accuracy of the enclosure.

## Ladder and covariance

In the unnormalized basis $(a^\dagger)^n|0\rangle$, creation advances
with weight 1 and annihilation steps back with weight n. Keep levels
$0\le n\le N$ for $1\le N\le1024$. The two operator products are
diagonal. At the last level, the path via N + 1 vanishes, giving

$$
[a_N,a_N^\dagger]=I-(N+1)|N\rangle\langle N|
$$

in normalized projector notation. Its trace vanishes. The top entry is −N,
and `defect` is the entry minus 1.

Use $[X,P]=i/2$, $s=e^r>0$, $u=(s+1/s)/2$ and $v=(s-1/s)/2$.
The map $a'=ua-va^\dagger$ preserves the commutator since $u^2-v^2=1$.
The vacuum covariance becomes diagonal with entries $1/(4s^2)$ and
$s^2/4$. A general real symmetric covariance needs positive diagonal
entries and $\sigma_{XX}\sigma_{PP}-\sigma_{XP}^2\ge1/16$.
The squeeze records require equality and zero correlation.

## Finite precision

The drift inputs use L = 1, $1<c_i<3$ and $99/100\le R<1$. The
precision is 24 significant bits for binary32 or 8 for bf16. All nonzero
quantities in these witnesses are normal. Both verifiers use integer
arithmetic to round the input curvatures, then every multiplication and
addition separately, to nearest with ties to even. Apply travel, the
second kick, travel and the first kick in that order to the basis rays.
There is no fused multiply-add.

The first trace and determinant are exact. Lowercase a, b, c and d are
the rounded entries. The displayed rounded trace includes a final
rounding of a + d. Recompute the stored determinant $ad-bc$ and
$1-(a+d)+(ad-bc)$ exactly. A certificate requires an interior exact map,
a rounded trace above 2, a changed determinant and a negative polynomial
value at 1. These conditions certify a stability reversal for the stored
linear map. They do not predict every subsequent rounded ray trajectory.
