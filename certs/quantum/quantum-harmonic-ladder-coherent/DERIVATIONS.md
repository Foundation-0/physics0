# Derivations and verification domains

## Algebraic Fock space

On the finite linear span of $e_n=(a^\dagger)^n e_0$, put
$\langle e_m,e_n\rangle=n!\,\delta_{mn}$. Write $c=a^\dagger$.
The columns $ce_n=e_{n+1}$ and $ae_n=ne_{n-1}$, with $ae_0=0$, have
integer entries. The factorial metric $G$ gives $a^T G=Gc$ because
$n(n-1)!=n!$ for $n>0$. Thus $ac$ and $ca$ have eigenvalues $n+1$ and $n$,
so $[a,c]=I$ and $N=ca$.

Take $X=c+a$, $Y=c-a$, $x=X/\sqrt2$ and $p=iY/\sqrt2$.
Then $[X,Y]=2I$, $[x,p]=iI$ and

$$
H=\frac{x^2+p^2}{2}=\frac{X^2-Y^2}{4}=N+\frac12 I.
$$

Both quadrature means vanish because neither ladder preserves the level.
The two shifted kets are orthogonal. Dividing their squared norms by $n!$
gives $n+1$ and $n$, including zero for the missing vacuum component. Hence

$$
V_x=\Delta x^2=V_p=\Delta p^2=n+\frac12,\qquad
\langle T\rangle_n=\langle V\rangle_n=\frac{n+1/2}{2},\qquad
V_x V_p-\frac14=n(n+1).
$$

The ground energy is $1/2>0$. Within the number basis only the vacuum attains
the uncertainty bound. [The verifier](certs/ladder.py) multiplies sparse
65-dimensional matrices for $0\le n<64$. The extra ket retains the upward
path from level 63. Independently it evaluates operator words on a symbolic
level, keeping a polynomial in $n$ for each final shift. Lowering from shift
$j$ multiplies the polynomial by $n+j$, so any path crossing the vacuum
vanishes at the corresponding input level.

## Finite-dimensional Wintner–Wielandt obstruction

For any $d\ge1$ and $A,B\in\mathbb Q^{d\times d}$,

$$
\operatorname{tr}(AB-BA)
=\sum_{i,j} A_{ij}B_{ji}-\sum_{i,j}B_{ij}A_{ji}=0.
$$

Exchange $i$ and $j$ in the second sum. Each monomial cancels, whereas
$\operatorname{tr}(I_d)=d\ne0$. The verifier collects the coefficients of
the formal monomials for each tested dimension. Setting the top creation
column to zero gives

$$
[a_d,c_d]=\operatorname{diag}(1,\ldots,1,1-d)=I_d-dP_{d-1},
$$

where $P_{d-1}$ projects onto the last ket. The top entry is $1-d$ and its
difference from the identity is $-d$. This trace argument concerns finite
dimensions. It makes no claim to prove the stronger bounded-operator theorem
on infinite-dimensional spaces.

## Number statistics and displacement

The coefficients of a coherent eigenvector in the algebraic basis satisfy
$(k+1)c_{k+1}=\alpha c_k$. The metric turns their squared magnitudes into
weights proportional to $\mu^k/k!$, where $\mu=|\alpha|^2$. Normalisation
therefore gives the Poisson law. For a thermal state the weights are
$(1-r)r^k$ with $r=\bar n/(1+\bar n)$. A Fock state has a single atom.

Write $F(t)=\mathbb E[(1+t)^N]$ and $m=\mathbb E[N]>0$. In each case
$F(0)=1$ and $(1+\ell t)F'(t)=mF(t)$. Differentiating at zero gives
$F''(0)=m(m-\ell)=\mathbb E[N(N-1)]$. Thus
$\operatorname{Var}(N)=F''(0)+m-m^2$ and
$Q=(\operatorname{Var}(N)-m)/m$.

| State | $F(t)$ | $\ell$ | Variance | $Q$ |
| --- | --- | ---: | --- | --- |
| Coherent | $\exp(mt)$ | 0 | $m$ | 0 |
| Fock, $m\ge1$ integer | $(1+t)^m$ | 1 | 0 | $-1$ |
| Thermal | $1/(1-mt)$ | $-m$ | $m+m^2$ | $m$ |

The [independent checks](certs/states.py) shift the probability sums using
$(k+1)P_{k+1}=mP_k$ or $P_{k+1}=rP_k$. No tail is truncated. At zero mean
$Q$ is undefined. Positive Fock levels are sub-Poissonian, and thermal
statistics are super-Poissonian.

For the coherent state, $a-\alpha$ annihilates the state and has the same
commutator with its adjoint as $a$. Centring therefore leaves both variances
at $1/2$ for any phase. Generation also computes the uncentred second moments
and subtracts the squared means for $\alpha=\sqrt m(3+4i)/5$.

## Bogoliubov squeezing and the Heisenberg bound

Expanding $b=ua+vc$ and $b^\dagger=\bar u c+\bar v a$ gives
$[b,b^\dagger]=(|u|^2-|v|^2)I$. Independently, for $u=A+iB$ and $v=C+iD$,
the induced real map on $(x,p)$ has matrix

$$
\begin{pmatrix} A+C & D-B \\ B+D & A-C \end{pmatrix}.
$$

Its determinant is $A^2+B^2-C^2-D^2$. Canonical commutation holds exactly
when this equals one. Subtracting one gives the coefficient of the defect
for every noncanonical mixture.

For any $s=e^r>0$, take $u=(s+s^{-1})/2$ and $v=(s-s^{-1})/2$. Then
$u+v=s$, $u-v=s^{-1}$ and $u^2-v^2=1$. Inverting the map in the $b$ vacuum
gives $V_x=(u-v)^2/2=1/(2s^2)$ and $V_p=(u+v)^2/2=s^2/2$. Their product
is $1/4$.

For centred operators $\delta x,\delta p$ and a normalised state in the
common domain, positivity requires

$$
0\le\|(\delta p-i\lambda\delta x)\psi\|^2
=V_p-\lambda+\lambda^2 V_x.
$$

At $\lambda=1/(2V_x)$ this becomes $(V_xV_p-1/4)/V_x$ for $V_x>0$.
The impossible pairs reduce the squeezed momentum variance by a fraction
$1/2$ or $2^{-64}$, giving a strictly negative result in both cases.

## Hermite polynomials and Gaussian moments

The [dense recurrence](certs/hermite.py) starts from $H_0=1$, $H_1=2x$ and
uses $H_{n+1}=2xH_n-2nH_{n-1}$. The [sparse Rodrigues construction](certs/rodrigues.py)
differentiates $P e^{-x^2}$ by replacing $P$ with $P'-2xP$, starting at
$P=1$. After $n$ steps it multiplies by $(-1)^n$. The constructions share no
polynomial routines. Coefficient comparison also checks

$$
H_n'=2nH_{n-1},\qquad H_n''-2xH_n'+2nH_n=0,\qquad H_n(-x)=(-1)^nH_n(x).
$$

For $n=0$ the derivative vanishes. Under the weight $e^{-x^2}/\sqrt\pi$,
$M_0=1$ and odd moments vanish. Integration by parts gives
$M_{2k}=(2k-1)M_{2k-2}/2=(2k-1)!!/2^k$. Contracting each coefficient
pair of $H_m,H_n$ against $M_{i+j}$ yields the Gram matrix. The reference
$2^n n!\,\delta_{mn}$ also follows by integrating the Rodrigues formula for
the higher degree by parts. Boundary terms vanish and the leading
coefficient is $2^n$.

## Integer range of the native kernels

For $x=p/q$ define $R_n=q^nH_n(p/q)$. The kernel uses
$R_{k+1}=2pR_k-2kq^2R_{k-1}$ and the Appell identities
$\partial_p R_n=2nR_{n-1}$ and $\partial_p^2 R_n=4n(n-1)R_{n-2}$,
with derivatives above the degree set to zero. The C reference differentiates
the finite sum

$$
R_n=n!\sum_{j=0}^{\lfloor n/2\rfloor}
\frac{(-1)^j(2p)^{n-2j}q^{2j}}{j!(n-2j)!}
$$

term by term and checks $q^2 R_n''-2pR_n'+2nR_n=0$.

Let $P_n$ be the sum with all signs positive at the maximum $|p|$ and $q$.
It bounds every partial sum and satisfies the recurrence with a plus sign.
The identity $q^2P_n''+2|p|P_n'=2nP_n$ bounds the derivative and differential
equation terms together. The largest factorial is $20!$, which fits in
signed 64 bits. Python checks the following bounds from the coefficients.

| Degrees | Maximum $\lvert p\rvert$ | Denominators | Maximum $2nP_n$ |
| --- | ---: | --- | ---: |
| 0–12 | 8 | 1–6 | 5981839585550794752 |
| 13–16 | 4 | 1–2 | 8798305145650675712 |
| 17–20 | 2 | 1 | 794830818473533440 |

Each rectangle includes both signs of $p$ and zero. The packed recurrence
uses two unsigned 32-bit partial products for a 64-bit word times a small
nonnegative factor, then restores parity. The bounds make the resulting
low 64 bits exact. No AVX-512 extension beyond AVX-512F is required.
For $1\le p,q\le32$, clearing the squeeze denominators gives
$(p^2+q^2)^2-(p^2-q^2)^2=4p^2q^2$, with the largest square $2048^2$.
