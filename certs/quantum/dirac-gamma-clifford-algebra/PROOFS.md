# Conventions and proofs

## Frames and similarity

Set $\eta=\operatorname{diag}(1,-1,-1,-1)$, $\varepsilon^{0123}=1$ and
$\gamma^5=i\gamma^0\gamma^1\gamma^2\gamma^3$. Let $X,Y,Z$ be the Pauli
matrices in that order, with $Y_{12}=-i$ in one-based indexing.
In the following blocks $I=I_2$ and $\sigma_k$ runs over $X,Y,Z$.

$$
\gamma_D^0=\begin{pmatrix}I&0\\0&-I\end{pmatrix},\qquad
\gamma_D^k=\begin{pmatrix}0&\sigma_k\\-\sigma_k&0\end{pmatrix},\qquad
\gamma_W^0=\begin{pmatrix}0&I\\I&0\end{pmatrix},\qquad
\gamma_W^k=-\gamma_D^k .
$$

The Majorana quadruple is purely imaginary.

$$
\left(
\begin{pmatrix}0&Y\\Y&0\end{pmatrix},
i\begin{pmatrix}Z&0\\0&Z\end{pmatrix},
\begin{pmatrix}0&-Y\\Y&0\end{pmatrix},
-i\begin{pmatrix}X&0\\0&X\end{pmatrix}
\right)
$$

For each target frame use $U=T/\sqrt d$. Take $(T,d)=(I_4,1)$ for Dirac.
For Weyl and Majorana respectively take $d=2$ and $A=I$ or $Y$ in

$$
T=\begin{pmatrix} I&A\\A&-I \end{pmatrix},\qquad
T^\dagger T=dI_4,\qquad T\gamma_D^\mu T^\dagger=d\gamma^\mu .
$$

These last two equalities certify the normalized unitary exactly in
Gaussian integers. The normalized Weyl matrix itself has irrational entries.
Its $\gamma^5$ is $\operatorname{diag}(I,-I)$, so the upper block is right-handed.

## Basis and uniqueness

The 16 ordered anticommutators give
$\{\gamma^\mu,\gamma^\nu\}=2\eta^{\mu\nu}I_4$.
Each frame also satisfies $\gamma^0(\gamma^\mu)^\dagger\gamma^0=\gamma^\mu$.
The verifier vectorizes the following 16 matrices and eliminates rows over
$\mathbb Q(i)$ without division.

$$
I_4,\quad \gamma^\mu,\quad
\sigma^{\mu\nu}=\tfrac i2[\gamma^\mu,\gamma^\nu]\ (\mu<\nu),\quad
\gamma^5\gamma^\mu,\quad \gamma^5
$$

The rank is 16. The dual of $\Gamma_B$ for the normalized trace pairing
is $\Gamma^B=\Gamma_B^\dagger$. Writing $s_\mu=\eta^{\mu\mu}$ with no sum,
the five groups acquire signs $1,s_\mu,s_\mu s_\nu,-s_\mu,1$ respectively.
Every entry satisfies $\operatorname{tr}(\Gamma_A\Gamma^B)=4\delta_A^B$.

The real algebra $\mathrm{Cl}_{1,3}(\mathbb R)$ acts on $\mathbb C^4$.
Its complexification is $M_4(\mathbb C)$ since reordering and removing
repeated indices leaves at most 16 monomials and the rank gives equality.
This also proves the similarity statement of Pauli's theorem. Any other
complex four-dimensional unital realization gives a homomorphism from
$M_4(\mathbb C)$ to itself. A nonzero ideal contains all matrix units by
left and right multiplication, so the kernel is zero. Let $F_{ij}$ be
the images of the matrix units and choose $0\ne w=F_{11}w$.
The columns $F_{i1}w$ form a basis, as applying $F_{1j}$ extracts the
$j$th coefficient times $w$. In this basis $F_{ij}$ are the usual matrix
units. Thus the change of basis intertwines all generators and is unique
up to scalar because the commutant is scalar. For frames obeying the
given adjoint convention, the intertwiner's adjoint times itself commutes
with all generators, so a scalar rescaling makes it unitary.

## Traces, slash and contractions

Chirality squares to $I_4$, is Hermitian and anticommutes with each
generator. Conjugation by it negates odd words, forcing zero trace.
Conjugating $\gamma^5$ by any generator gives zero trace by the same
argument. The verifier evaluates the singleton and triple traces, the
16 two-generator traces with and without $\gamma^5$, and all quartets.

$$
\begin{aligned}
\operatorname{tr}(\gamma^\mu\gamma^\nu)&=4\eta^{\mu\nu},\\
\operatorname{tr}(\gamma^5\gamma^\mu\gamma^\nu)&=0,\\
\operatorname{tr}(\gamma^\mu\gamma^\nu\gamma^\rho\gamma^\sigma)
 &=4(\eta^{\mu\nu}\eta^{\rho\sigma}-\eta^{\mu\rho}\eta^{\nu\sigma}
      +\eta^{\mu\sigma}\eta^{\nu\rho}),\\
\operatorname{tr}(\gamma^5\gamma^\mu\gamma^\nu\gamma^\rho\gamma^\sigma)
 &=-4i\varepsilon^{\mu\nu\rho\sigma}.
\end{aligned}
$$

For a contravariant vector $p=(E,p^1,p^2,p^3)$ write
$D(p)=p_\mu\gamma^\mu=E\gamma^0-\sum_k p^k\gamma^k$.
Symmetrizing the square gives
$D(p)^2=\tfrac12 p_\mu p_\nu\{\gamma^\mu,\gamma^\nu\}=p^2I_4$.
The recovered components $\operatorname{tr}(\gamma^\mu D(p))/4=p^\mu$
fix the spatial signs that the square loses.

Write $C(M)=\sum_\mu s_\mu\gamma^\mu M\gamma^\mu$.
Both Python verifiers test each identity on every tuple of coordinate
generators. Multilinearity extends the equalities to arbitrary rational
four-vectors, including null vectors.

$$
\begin{aligned}
C(I_4)&=4I_4, & C(D(a))&=-2D(a),\\
C(D(a)D(b))&=4(a\cdot b)I_4, &
C(D(a)D(b)D(c))&=-2D(c)D(b)D(a).
\end{aligned}
$$

## Spin sums

Assume $E>0$, $m>0$ and $p^2=m^2$. The factorization
$(D(p)-mI_4)(D(p)+mI_4)=0$ gives complementary idempotents
$\Lambda_\pm=(mI_4\pm D(p))/(2m)$. Both products between them vanish,
their sum is $I_4$, their traces are two and $(D(p)\mp mI_4)\Lambda_\pm=0$.
These are eigenspace projectors for the slash operator.

Split $T$ into its first and last two columns $T_+,T_-$. Define
$U_p=(D(p)+mI_4)T_+$, $V_p=(D(p)-mI_4)T_-$ and $\bar W=W^\dagger\gamma^0$.
The verifier constructs both pairs of spinors and checks

$$
U_p\bar U_p=d(E+m)(D(p)+mI_4),\qquad
V_p\bar V_p=d(E+m)(D(p)-mI_4).
$$

Indeed $T_\pm T_\pm^\dagger=d(I_4\pm\gamma^0)/2$ and
$\{D(p),\gamma^0\}=2EI_4$. Dividing the spinors by $\sqrt{d(E+m)}$
would give the usual spin sums. Keeping the factor on the right preserves
exact rational arithmetic. The two column norm matrices are
$\bar U_p U_p=2md(E+m)I_2$ and $\bar V_p V_p=-2md(E+m)I_2$.

## Spin transformations and chirality

For $S^{\mu\nu}=\tfrac i4[\gamma^\mu,\gamma^\nu]$, all 36 ordered
generator pairs obey

$$
[S^{\mu\nu},S^{\rho\sigma}]
=i(\eta^{\nu\rho}S^{\mu\sigma}-\eta^{\mu\rho}S^{\nu\sigma}
-\eta^{\nu\sigma}S^{\mu\rho}+\eta^{\mu\sigma}S^{\nu\rho}).
$$

Each generator commutes with $\gamma^5$ and obeys
$S^\dagger\gamma^0=\gamma^0 S$. Hence $B=\exp(-itS)$ preserves
$B^\dagger\gamma^0B=\gamma^0$ for real $t$, as differentiation shows.
Spatial rotation generators are Hermitian. Each boost generator
$S^{0k}=i\alpha_k/2$ is anti-Hermitian with square $-I_4/4$,
where $\alpha_k=\gamma^0\gamma^k$ is a traceless Hermitian involution.
Boost eigenvalues $e^{\pm t/2}$ preclude unitarity for $t\ne0$.
The exact finite examples $B=(5I_4\pm3\alpha_k)/4$ preserve the Dirac
scalar $\bar\psi\psi$ and change the ordinary norm for some spinors.

The complementary Hermitian projectors $P_{L,R}=(I_4\mp\gamma^5)/2$
have rank two. Since $P_L\gamma^0=\gamma^0P_R$ and both projectors commute
with $\gamma^0\gamma^\mu$, writing $\psi_j=P_j\psi$ gives

$$
\bar\psi\gamma^\mu\psi=\bar\psi_L\gamma^\mu\psi_L+\bar\psi_R\gamma^\mu\psi_R,
\qquad
m\bar\psi\psi=m(\bar\psi_L\psi_R+\bar\psi_R\psi_L).
$$

Both same-chirality scalar blocks vanish and both mixed blocks have rank
two. This rules out a Dirac scalar built from a single chiral component.
Majorana mass terms involve charge conjugation and lie outside that claim.

## Two distinct dimension obstructions

**Matrix size.** For invertible anticommuting $N\times N$ matrices,
$\det(AB)=\det(-BA)=(-1)^N\det(AB)$. Cancellation excludes every odd
$N$, including 1, 3 and 5. For $N=2$ the three traceless Pauli matrices
span the traceless subspace, since adjoining $I_2$ gives rank four.
For $M=\sum c_j\sigma_j$, the equations $\{M,\sigma_k\}=2c_kI_2=0$
force $M=0$. This also excludes any choice of four generators. Each is
traceless by conjugation by another generator, and cyclicity forces their
trace Gram matrix to be $2\eta$, of rank four in a space of dimension
three. The exhibited frames attain the minimum complex size four.

**Spacetime dimension.** In odd dimension $D=2n+1$, moving any generator
through the volume product $\omega$ crosses $2n$ others. The product is
central and invertible. On an irreducible complex module it acts as a
nonzero scalar, since any eigenspace is invariant. An operator
anticommuting with every generator would anticommute with this odd
product, hence vanish. The Pauli-word verifier checks $D=3,5$, including
that products span all $4^n$ matrix directions. The argument allows
reducible modules with opposite volume eigenvalues.

## Native integer bounds

Each signed component of a dense input has magnitude at most $2^{42}$
in one operand and $2^{15}$ in the other. The roles alternate across
lanes. A result component sums eight signed products and has magnitude
at most $2^{60}$. The separate reference uses
$(a+b)(c+d)-ac-bd=ad+bc$, whose initial product is bounded by $2^{59}$.
For slash inputs bounded by 127 each matrix component is at most 508.
Four contracted terms contribute at most $32\cdot508^2$ because gamma
matrices only permute entries and change phases.

For the native mass shell choose $x,y,z\in\{-8,\ldots,7\}$,
$r^2=x^2+y^2+z^2$, $E=1024+r^2$, $\mathbf p=64(x,y,z)$ and $m=1024-r^2$.
Then $E^2-|\mathbf p|^2=m^2$ and $m\ge832$. For $N=D(p)+mI_4$ the
test is $N^2=2mN$. Components of $N$ are bounded by 3776, giving
$8\cdot3776^2<2^{27}$ for the square.

Splitting each input bit pattern into 32-bit halves gives
$ab\equiv a_0b_0+2^{32}(a_1b_0+a_0b_1)\pmod{2^{64}}$.
The vector kernels use unsigned partial products and 64-bit lane sums.
The bounds ensure the final bit patterns represent the exact signed
integers on these datasets. Arbitrary unbounded inputs require the
Python implementation.
