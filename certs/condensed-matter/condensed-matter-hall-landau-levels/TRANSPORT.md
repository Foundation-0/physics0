# Transport identities and assumptions

## Two-dimensional inversion

Write $M(a,b)=aI+bJ$ with $J_{12}=1$, $J_{21}=-1$ and zero diagonal.
Then $J^2=-I$ and $M(a,b)M(a,-b)=(a^2+b^2)I$. For rational $a,b$,
the only singular point is $(0,0)$. Hence

$$
\sigma=M(a,b),\qquad
\rho=\sigma^{-1}=M\left(\frac{a}{a^2+b^2},\frac{-b}{a^2+b^2}\right).
$$

In units of $e^2/h$ for conductivity and $h/e^2$ for sheet resistivity,
$a=0$ and $b=\nu\ne0$ give $\rho_{xx}=0$ and $\rho_{xy}=-1/\nu$.
The Hall current runs perpendicular to the field. For every real current
density $j$, the dissipated power per area is
$j^\top\rho j=\rho_{xx}|j|^2=0$. Thus a bulk with no longitudinal
conduction can have zero longitudinal voltage drop at finite current.
A longitudinal measurement alone cannot establish a bulk energy gap.
The measured transverse ratio $E_y/j_x$ at $j_y=0$ is $\rho_{yx}$,
the negative of the upper-right component used here.

For $a>0$ and $b\ne0$,

$$
\frac1a-\rho_{xx}=\frac{b^2}{a(a^2+b^2)}>0,\qquad
0<\rho_{xx}<\frac{a}{b^2}.
$$

At fixed nonzero $b$, sending $a$ to zero from above forces the tensor
answer to zero while the scalar reciprocal diverges. At $b=0$, scalar
inversion works for every nonzero $a$. For example, the data follow
$a=10^{-k}$ for $1\le k\le6$ with $b=0,\pm1$.

The [Hall data](data/hall.jsonl) encode $(a,b)=(u,v)/h$ and
$(\rho_{xx},\rho_{xy})=h(x,y)/D$. Here the field `h` is a positive
common denominator. The exact integer checks are

$$
D=u^2+v^2>0,\qquad ux-vy=D,\qquad uy+vx=0.
$$

The grid contains primitive triples with $0\le u\le24$, $|v|\le32$,
$1\le h\le9$, excluding $u=v=0$. It adds both signs of every sampled
plateau, the limit sequences above, and $(10^6,-999999,1)$ to exercise
products wider than 32 bits. [The rational verifier](transport_verify.py)
multiplies the full matrices in both orders and checks their determinants.

## Landau orbitals and filling

Use one spin species, $B>0$, $\Phi_0=h/e$, and $b=B/\Phi_0$ in this
section. In Landau gauge, fixing momentum along $y$ leaves a shifted
harmonic oscillator in $x$. Its center depends on momentum and its energy
does not. With $\hbar\omega_c=1$, the symmetrized product
$(a^\dagger a+aa^\dagger)/2$ gives $E_n=n+1/2$ for $n=0,1,\ldots$.
In the unnormalized polynomial basis, multiplication by $z$ raises and
differentiation lowers. The two products have eigenvalues $n$ and $n+1$
on $z^n$. The [level table](data/levels.jsonl) checks the first 64.

On a rectangular magnetic torus of area $A=L_xL_y$, periodicity along
$y$ quantizes $k_y=2\pi j/L_y$. Choose the orientation so that the
guiding centers have coordinates $X_j=j/(bL_y)$. Translating $X_j$
by $L_x$ shifts $j$ by $bA$. Magnetic boundary conditions are compatible
when $N_\Phi=bA$ is a positive integer. They identify coefficients whose
indices differ by $N_\Phi$, with one free amplitude per residue.
Distinct residues use disjoint Fourier modes. Each oscillator level
therefore has exactly $N_\Phi$ independent orbitals.

Threading one axial flux quantum shifts the boundary twist by $2\pi$,
advancing $j$ by one at fixed perpendicular field. The first return
occurs after $N_\Phi$ shifts. The verifier counts this orbit at both
endpoints of every density sample. This twist and a change of the
perpendicular field are separate operations.

## Středa response

Assume an incompressible continuum branch at fixed chemical potential
$\mu$, with the same filling $\nu$ locally as $b$ changes. The ideal
density law $n=N/A=\nu b$ makes the reduced
[Středa response](https://doi.org/10.1103/PhysRevA.102.063316) exact,

$$
\sigma_{xy}=\left(\frac{\partial n}{\partial b}\right)_\mu
=\frac{n(b+\Delta b)-n(b)}{\Delta b}=\nu .
$$

The derivative refers to the thermodynamic branch. Finite tori supply
commensurate secants. For reduced $\nu=p/d$, choose
$(N,N_\Phi)=(kp,kd)$ and $(N',N'_\Phi)=((k+1)p,(k+1)d)$ at equal area.
Thus $\Delta b=d/A$ and $\Delta n=p/A$. The code checks these identities
and matches each inverse to the independent tensor table.
It assumes the branch persists. It does not construct an interacting
many-body gap from a rational number.

The [filling table](data/landau.jsonl) uses integers $1$ through $12$
and Jain labels $\nu=p/(2mp\pm1)$ for $1\le m\le4$, $1\le p\le8$.
The $p=1$ positive sign gives the Laughlin sequence. Each denominator
is odd and coprime to $p$ since every common divisor divides one.
The integer rows use $m=0$ and the positive sign. Four sample sizes
per label yield 304 rows and 72 distinct fillings. Fields `B` and `B1`
store flux densities in units of $\Phi_0$ per unit area.

## Classical obstruction

For fixed positive carrier density $n$, charge magnitude $e$, mass $m$
and finite relaxation time $\tau$, set $\beta=eB\tau/m$ and
$\sigma_0=ne^2\tau/m$. The [Drude calculation](https://arxiv.org/pdf/1606.06687#page=10)
uses $\sigma=\sigma_0 M(1,-\beta)/(1+\beta^2)$.
Consequently

$$
\rho_{xx}=\frac{m}{ne^2\tau}>0,\qquad
\rho_{xy}=\frac{B}{ne},\qquad
\frac{d\rho_{xy}}{dB}=\frac1{ne}>0 .
$$

This choice makes $\rho_{xy}$ positive for positive $B$. The earlier
quantum convention assigns positive $\sigma_{xy}$ to positive filling.
Reversing the Hall orientation flips both transverse signs and preserves
the obstruction. [The Drude table](data/drude.jsonl) checks the exact
slope and inverse at the ends of 720 rational intervals, including
negative and zero fields.

The affine law rules out any flat interval for this fixed-parameter
model. In ordinary quantum Hall samples, Landau quantization and
[localization of bulk states](https://arxiv.org/pdf/1606.06687#page=51)
explain how a plateau can persist during a field sweep at fixed density.
The Drude calculation alone cannot establish a necessary microscopic
mechanism for every possible plateau.
