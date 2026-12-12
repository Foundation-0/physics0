# Proofs and executable certificates

Assume an isotropic equilibrium photon gas in the continuum limit, with
two polarizations, positive temperature and no zero-point contribution.
Write $x=h\nu/(k_B T)$ and $E=e^x$. The analytic arguments below apply
to positive real $x$. The integer and rational checks specialize them
to finite data and verify the indicated polynomial identities.

## Spectral bounds and limits

For any integer $N\geq 0$ let $L_N=\sum_{j=0}^N x^j/j!$. Every omitted
term is positive. When $x<N+2$, the ratios after the first omitted term
are at most $x/(N+2)$ and eventually strictly smaller. Summing the
geometric majorant gives

$$
L_N < E < L_N+\frac{x^{N+1}}{(N+1)!}\frac{1}{1-x/(N+2)} = H_N.
$$

For every $x>0$, $E>1+x$ already follows from $L_1$. Thus
$0<x<E-1<E$. Taking reciprocals and multiplying by $x^3$ proves

$$
0<f_W=x^3/E<f_P=x^3/(E-1)<f_{\rm RJ}=x^2.
$$

Both gaps are strict. Their numerators after clearing positive
denominators are $x^3$ for $f_P-f_W$ and $x^2(E-1-x)$ for
$f_{\rm RJ}-f_P$. This rules out a counterexample at any positive $x$.

One can always increase $N$ until $L_N>1+x$ and $H_N-L_N<1$,
since the factorial dominates each fixed exponential sequence $x^N$.
Then even the independent intervals separate. On the stored grid
$N=3\lceil x\rceil+40$ gives width below $10^{-20}$.
For $x=a/b$ the checker verifies the tail by the integer identity

$$
(H_N-L_N)(N+1)!\, b^N((N+2)b-a)=(N+2)a^{N+1}.
$$

### Small and large frequencies

Set $D(x)=(e^x-1)/x$ with $D(0)=1$. Its reciprocal is analytic at zero.
For $c_k=B_k/k!$, $B_1=-1/2$, the triangular equations

$$
\sum_{k=0}^r \frac{c_k}{(r-k+1)!} =
\begin{cases}1 & r=0,\\0 & 1\le r\le 16\end{cases}
$$

determine the coefficients uniquely. They certify
$(\sum_{k=0}^{16}c_k x^k)(\sum_{j=1}^{17}x^{j-1}/j!)\equiv 1\bmod x^{17}$.
The first terms are

$$
\frac{f_P}{f_{\rm RJ}} = \frac{x}{e^x-1}
= 1-\frac{x}{2}+\frac{x^2}{12}-\frac{x^4}{720}
+\frac{x^6}{30240}-\frac{x^8}{1209600}+O(x^{10}).
$$

In particular the quadratic truncation has error $O(x^4)$. Dividing
by $x$ gives the Laurent series for the Bose factor. For $z=e^{-x}$
and every integer $M\ge1$ the high-frequency expansion has exact remainder

$$
f_P=x^3\left(\sum_{n=1}^M z^n+\frac{z^{M+1}}{1-z}\right).
$$

Thus $(f_P-f_W)/f_P=e^{-x}$ vanishes at high frequency. At low frequency
$0<f_W/f_P=1-e^{-x}<x$ by integration of $e^{-t}<1$ over $(0,x)$.
The Wien approximation captures a vanishing fraction of the signal.

## Two displacement laws

Spectral radiance per unit frequency is
$B_\nu=2h\nu^3/[c^2(e^x-1)]$. Changing variables requires the Jacobian
$B_\lambda=B_{c/\lambda}\,c/\lambda^2$. Thus at fixed $T$ the two
maximizations reduce to $x^q/(e^x-1)$ with $q=3$ for frequency and
$q=5$ for wavelength, where $x=hc/(\lambda k_B T)$ in the latter.
The wavelength map is decreasing and preserves the location of the
maximum under reparametrization.

The derivative in $x$ has sign $A_q(x)=(q-x)e^x-q$, since the other
factor $x^{q-1}/(e^x-1)^2$ is positive. Now $A_q(0)=0$,
$A_q'(x)=(q-1-x)e^x$ and $A_q(q)=-q$. There is exactly one positive
root, in $(q-1,q)$, and the derivative changes from positive to
negative. All endpoints below have $q-x>0$, so the lower exponential
bound proves the left sign and the upper bound proves the right sign.

| $q$ | Left endpoint $l$ | Right endpoint $r$ | Certified signs |
| ---: | ---: | ---: | --- |
| 3 | $28214393/10^7$ | $28214394/10^7$ | $A_3(l)>0>A_3(r)$ |
| 5 | $49651142/10^7$ | $49651143/10^7$ | $A_5(l)>0>A_5(r)$ |

Consequently $x_\lambda/x_\nu>49651142/28214394>1759/1000$.
The peak coordinates obey $\nu_{\rm peak}=x_\nu k_B T/h$ and
$\lambda_{\rm peak}=hc/(x_\lambda k_B T)$, so
$\lambda_{\rm peak}\nu_{\rm peak}=c x_\nu/x_\lambda<c$.

## Moments and Euler's formula

For every integer $m\ge1$, nonnegativity permits integration of the
geometric series term by term by monotone convergence. Substitute $y=nx$
in each integral to obtain

$$
I_m=\int_0^\infty \frac{x^m}{e^x-1}\,dx
=\sum_{n=1}^\infty n^{-m-1}\int_0^\infty y^m e^{-y}\,dy
=m!\,\zeta(m+1).
$$

Indeed $H(y)=m!\sum_{j=0}^m y^j/j!$ satisfies $H-H'=y^m$.
The primitive $-e^{-y}H(y)$ vanishes at infinity and equals $-m!$
at zero. The series converges by the integral test. The verifier checks
the derivative coefficients for $1\le m\le15$.

Define $B_s(t)$ by the generating function
$\sum_{s\ge0}B_s(t)w^s/s!=we^{tw}/(e^w-1)$. Differentiation, endpoint
subtraction and integration from 0 to 1 respectively give

$$
B_s'=sB_{s-1},\qquad B_s(1)-B_s(0)=[s=1],\qquad
\int_0^1 B_s(t)\,dt=0 \quad(s\ge1).
$$

The bracket $[s=1]$ is one for $s=1$ and zero otherwise. For $n\ne0$, integrate
against $e^{-2\pi i n t}$. Integration by parts gives the boundary
contribution $-[s=1]/(2\pi i n)$ and $s/(2\pi i n)$ times the previous
coefficient. The constant polynomial has vanishing coefficients for $n\ne0$, so
$\widehat B_s(n)=-s!/(2\pi i n)^s$. For $s=2k\ge2$ the periodic
extension is continuous and piecewise smooth. Its Fourier series
converges to $B_{2k}(0)=B_{2k}$ at zero and converges absolutely.
Pairing the two signs of $n$ gives

$$
B_{2k}=(-1)^{k+1}\frac{2(2k)!}{(2\pi)^{2k}}\zeta(2k),
\qquad
\zeta(2k)=\frac{(-1)^{k+1}B_{2k}(2\pi)^{2k}}{2(2k)!}.
$$

The verifier expands each even polynomial through degree 16, checks its
mean and every boundary jump through derivative $s-1$, then checks the
coefficient at zero. In particular

| $m$ | $B_{m+1}$ | $\zeta(m+1)$ | $I_m$ |
| ---: | ---: | ---: | ---: |
| 1 | $1/6$ | $\pi^2/6$ | $\pi^2/6$ |
| 3 | $-1/30$ | $\pi^4/90$ | $\pi^4/15$ |
| 5 | $1/42$ | $\pi^6/945$ | $8\pi^6/63$ |

These identities agree with the [zeta integral](https://dlmf.nist.gov/25.5#E1)
and [Bernoulli Fourier expansion](https://dlmf.nist.gov/24.8#E1).

### Three rational intervals for the fourth zeta value

Take $\alpha=\arctan(1/5)$ and $\beta=\arctan(1/239)$.
The double-angle formula gives $\tan(2\alpha)=5/12$ and
$\tan(4\alpha)=120/119$. Thus $0<4\alpha-\beta<\pi/2$ and its tangent
is 1. It follows that $\pi=16\alpha-4\beta$. The alternating series for
$\arctan(1/q)$ brackets each angle between its first $2r$ and $2r+1$
terms. Taking $r=16$ and $5$ respectively and reversing the second
interval on subtraction gives width below $10^{-45}$ for $\pi$.
Raising both positive endpoints to the fourth power and dividing by 90
gives the comparison interval $(z_-,z_+)$.

Write $S_N=\sum_{n=1}^N 1/n^4$. Strict decrease of $t^{-4}$ gives

$$
S_N < \zeta(4) < S_N + \int_N^\infty t^{-4}\,dt
= S_N+\frac{1}{3N^3}.
$$

All 256 prefixes through $S_{256}$ are summed as exact fractions.
Each open interval contains the entire Machin interval. Two further
checks avoid relying on a decimal approximation to either constant.

1. **Telescoping bound.** Put
   $R_7(j)=(6j^{-3}-9j^{-4}+6j^{-5}-3j^{-7})/18$ and
   $R_9(j)=R_7(j)+2/(9j^9)$. The polynomial
   $18 j^d(j+1)^d(R_d(j)-R_d(j+1)-(j+1)^{-4})$
   has coefficients in ascending order
   $(-3,-21,-57,-72,-36)$ for $d=7$ and
   $(4,36,141,309,402,297,99)$ for $d=9$. The checker expands these
   products with integers. Their signs on $j>0$ and $R_d(\infty)=0$
   place the tail strictly between $R_7(N)$ and $R_9(N)$.
   At $N=256$ this gives width $1/21250649172913403461632$.
2. **Direct integral test.** At $N=4{,}000{,}000$, let $D=10^{36}$ and
   $A=\sum_{n=1}^N\lfloor D/n^4\rfloor$. Then
   $a=A/D\le S_N < b=(A+N)/D$. The checker proves
   $b<z_-<z_+<a+1/(3N^3)$, implying both strict inequalities for
   the exact $S_N$. Even including the floor errors, the enclosing
   interval has width $N/D+1/(3N^3)<10^{-20}$.

## Integrated radiation and thermodynamics

For specific intensity $B_\nu$, integrating over all directions gives
spectral energy density $u_\nu=4\pi B_\nu/c$. With
$d\nu=(k_B T/h)\,dx$, integration yields

$$
u=\frac{8\pi k_B^4}{h^3c^3} T^4 I_3
=aT^4,\qquad a=\frac{8\pi^5 k_B^4}{15h^3c^3}.
$$

The outward flux uses the projected solid angle
$2\pi\int_0^1 t\,dt=\pi$, where $t$ is the cosine of the polar angle.
Hence the flux is $cu/4=\sigma T^4$, $\sigma=ac/4$.
For momentum transport the two projections give the angular average
$\tfrac12\int_{-1}^1 t^2\,dt=1/3$, so $P=u/3$.

With $U=aVT^4$, the first law gives the exact differential
$dS=(dU+P\,dV)/T=4aVT^2\,dT+(4/3)aT^3\,dV$. Taking entropy zero at
zero temperature gives

$$
S=\frac43 aVT^3,\quad F=U-TS=-\frac13 aVT^4,\quad
G=U+PV-TS=0.
$$

Equilibrium photon number is free to change. The extensive Euler relation
$G=\mu N$ gives $\mu=0$ for $N>0$, and $V\,dP=S\,dT$ verifies
Gibbs–Duhem. Differentiating $F$ yields $S=-F_T$ and $P=-F_V$, so
$S_V=P_T=4aT^3/3$. Also $C_V=U_T=4aVT^3$.
These agree with the [photon gas equations of state](https://mochizuki-tus.github.io/UnivPhys_Textbook_EN/ch53_photons_phonons.html).

On a reversible adiabat, constant $S$ is equivalent to constant $VT^3$.
Since $P^3 V^4=(a/3)^3(VT^3)^4$ and all quantities are positive, this
is equivalent to constant $PV^{4/3}$. The adiabatic exponent is $4/3$.

On an isobar $P_T>0$ fixes $T=(3P/a)^{1/4}$. Enthalpy $H=U+PV=4PV$
can still increase with $V$. The inverse response
$(\partial T/\partial H)_P=0$ is exact. The notation $C_P=\infty$
expresses this singularity. An ordinary finite derivative
$(\partial H/\partial T)_P$ does not exist.

## Integrated obstructions

For any finite budget $B>0$, take $X=\lceil(3B)^{1/3}\rceil+1$.
The certificate $(X-2)^3<3B\le(X-1)^3<X^3$ proves
$\int_0^X x^2 dx=X^3/3>B$. The classical integral is unbounded.
In contrast, the positive Planck tail implies
$\int_0^X f_P\,dx<I_3=\pi^4/15<13/2$ for every finite positive $X$.
The last inequality uses the upper Machin endpoint.

The Wien term integrates to $3!=6$. All omitted terms of the Bose
series contribute positively, with deficit
$6\sum_{n\ge2}n^{-4}>6/16=3/8$. The fractional loss is
$1-1/\zeta(4)>19/250=7.6\%$, checked against $z_-$.
Here $n$ indexes exponential terms in the occupation factor.

## Floating-point witnesses

At $10^{-8}$ the subtraction of 1 from the rounded binary64 exponential
is exact. The small denominator magnifies the prior rounding error.
For both the decimal argument and its represented binary64 value the
checker bounds the relative error of the direct quotient between
$10^{-8}$ and $1.2\cdot10^{-8}$. Using the exponential-minus-one
function reduces it below $5\cdot10^{-16}$. The exact degree-eight
Bernoulli truncation gives relative error below $10^{-87}$.

For binary32 the script rounds after each operation and proves each
relevant rounding decision using adjacent-value midpoints. At $x=90$,
$e^{90}$ exceeds the round-to-nearest overflow threshold
$2^{128}-2^{103}$. The direct result is $729000/(+\infty)=+0$.
The alternative $x^3e^{-x}/(1-e^{-x})$ uses a positive subnormal
exponential, with gradual underflow assumed. Its result is approximately
$5.9734325\cdot10^{-34}$, six binary32 steps below the correctly
rounded Planck value. The relative error lies between $4\cdot10^{-7}$
and $5\cdot10^{-7}$.
