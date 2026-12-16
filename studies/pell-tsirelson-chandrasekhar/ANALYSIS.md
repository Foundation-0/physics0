# When is the defect forced?

## Rational CHSH directions

The [Bell certificate](../../certs/quantum/quantum-bell-chsh-tsirelson/PROOFS.md) already gives the operator bound, a sequence approaching it, the gap formula, the Schur complement and the obstruction for every completion of the PR box. There is a converse question. Which rational directions can attain the smallest gap allowed by their denominator?

Take a rational point $(c,s)=(A/D,B/D)$ on the unit circle with least common denominator $D>0$. Thus $A^2+B^2=D^2$. In the repository's orthogonal-setting family the CHSH score is $S=2r(c+s)$. At $r=1$,

$$
8-S^2=4(c-s)^2=\frac{4(A-B)^2}{D^2}\ge\frac4{D^2}.
$$

Equality of the two legs would give a rational square root of $1/2$. Consequently the lower bound is attained precisely for $|A-B|=1$. With $L=|A+B|$ this becomes

$$
L^2-2D^2=-1.
$$

Conversely $L$ is odd and $(L-1)/2,(L+1)/2$ are coprime legs with hypotenuse $D$. Swapping and simultaneous reversal of the legs gives the other signs for the squared score. The alternative $D^2-2b^2=\pm1$ with an integer auxiliary variable already fails at $D=5$.

For every solution with $D>1$ we have $4/3<L/D<3/2$ (the case $D=2$ is impossible). Multiplication by $3-2\sqrt2$ gives $(3L-4D,3D-2L)$, again positive, with smaller denominator and the same norm. Descent ends at $(1,1)$. Reversing gives exactly

$$
L_k+D_k\sqrt2=(1+\sqrt2)^{2k+1},\qquad
D_0=1,\quad D_1=5,\quad D_{k+1}=6D_k-D_{k - 1}.
$$

Indeed the step $3+2\sqrt2$ has minimal polynomial $X^2-6X+1$. In the convention $P_0=0,P_1=1,P_{j+2}=2P_{j+1}+P_j$, the coefficient of $\sqrt2$ in $(1+\sqrt2)^j$ is $P_j$, so $D_k=P_{2k+1}$. Only the degenerate axis example has $D=1$. At each height cap $D_k$ no smaller denominator matches the gap, by the same lower bound.

To recover the directions in [`quantum.py`](../../certs/quantum/quantum-bell-chsh-tsirelson/proof/quantum.py), start with $(u,v)=(2,1)$ at $k=1$ and iterate $(2u+v,u)$. The slopes $v/u$ iterate $x\mapsto1/(2+x)$, giving the continued fraction convergents to $\sqrt2-1$. Set

$$
(A,B,D)=(u^2-v^2,2uv,u^2+v^2).
$$

Here $A-B$ starts at $-1$ and negates at each step. Direct expansion gives $L'=3L+4D$ and $D'=2L+3D$. Thus the list begins with $5,29,169,985$ and the corresponding deficits are $4/25,4/841,4/28561,4/970225$. For arbitrary real $r$ the equality sequence gives $8-S^2=8(1-r^2)+4r^2/D_k^2$. A rational point outside it, $(5,12)/13$, has deficit $196/169$ at $r=1$.

## The matrix test has a different boundary

Write

$$
E=r\begin{pmatrix}c&s\\s&-c\end{pmatrix},\qquad
G=\begin{pmatrix}I&E\\ E^T&I\end{pmatrix}.
$$

Since $E^TE=r^2I$, elimination of the first block by congruence gives $I_2\oplus(1-r^2)I_2$. The same identity gives $\det(\lambda I-G)=((\lambda-1)^2-r^2)^2$ by block elimination away from $\lambda=1$, hence identically. Independently, set $B_0=I$, $c_j=-\operatorname{tr}(GB_{j-1})/j$ and $B_j=GB_{j-1}+c_j I$. Faddeev–LeVerrier, or expansion of the square, yields

$$
(c_1,c_2,c_3,c_4)=(-4,6-2r^2,-4+4r^2,(1-r^2)^2).
$$

Ignoring zero coefficients, count variations in $p(\lambda)$ and $p(-\lambda)$ including the leading 1. The counts are exact since all four roots are real. Equivalently read off the two double roots $1\pm r$.

| Range | Positive | Negative | Zero | Each principal triple |
|---|---:|---:|---:|---:|
| $\lvert r\rvert<1$ | 4 | 0 | 0 | $1-r^2$ |
| $\lvert r\rvert=1$ | 2 | 0 | 2 | 0 |
| $\lvert r\rvert>1$ | 2 | 2 | 0 | $1-r^2$ |

The order-two minors are $1,1-r^2c^2,1-r^2s^2$ with repetitions. The principal-minor criterion therefore gives the same PSD interval $[-1,1]$. Inside it $S^2\le8r^2\le8$. Saturation requires both $|r|=1$ and $c=s=\pm1/\sqrt2$. A score alone cannot certify PSD, for $(c,s,r)=(1,0,5/4)$ gives $S=5/2$ and a negative triple. The Werner visibility range used in the Bell experiment is $0\le r\le1$. Optimising the angles there gives CHSH violation for $r^2>1/2$, including positive definite examples.

For the Popescu–Rohrlich correlators $(1,1,1,-1)$, the probabilities $(1+abE_{xy})/4$ for $a,b=\pm1$ have uniform marginals for each setting, and $S=4$. With zero same-party entries $\det G=1$ yet the triple $(A_0,B_0,B_1)$ has determinant $-1$. Allow a free real correlation $t$ between Alice's settings. The triples with both Alice settings have determinants $-(1-t)^2$ and $-(1+t)^2$, independent of Bob's free entry. Their sum is strictly negative. Taking real parts of a Hermitian PSD completion would preserve positivity on real vectors, so even a complex completion is impossible.

## Which H-function is being discretised?

Let $d\nu$ be uniform measure on $(0,1)$ or a probability rule with positive weights at distinct $0<x_i\le1$. Set $w=\varpi_0\in(0,1]$, $\rho=\sqrt{1-w}$, and write

$$
H(x)=1+\frac w2 xH(x)\int\frac{H(y)}{x+y}\,d\nu(y),\qquad
a_j=\int x^jH(x)\,d\nu(x),\quad M_j=\int x^j\,d\nu(x).
$$

The same measure is used in the equation and in the moments. Sampling a continuum solution at the quadrature nodes is a different calculation. The flux called $H$ in [the slab study](../../certs/thermal-statistical/radiative-transfer-chandrasekhar/README.md#plane-parallel-transport) is also a different quantity. The shared input here is its angular rule.

Start the right-hand iteration at 1. It increases by positivity. Symmetrising the kernel gives the mass update $b\mapsto1+wb^2/4$, so the masses increase to the smaller fixed point $2/(1+\rho)$. Monotone convergence gives a finite almost everywhere, minimal solution with this mass. Thus

$$
\frac w2a_0^2-2a_0+2=0,\qquad a_0=\frac2{1+\rho},\qquad 1-\frac w2a_0=\rho.
$$

For $w<1$ the larger solution would give a negative last expression. In particular $w=3/4$ gives $4/3$, while $w=1/2$ gives $4-2\sqrt2$. There is no general restriction to $\mathbb Q(\sqrt3)$ for rational albedos.

For every $j\ge1$ multiply the equation by $x^{2j}$, integrate, exchange $x,y$ and average. The quotient $(x^{2j+1}+y^{2j+1})/(x+y)$ is the alternating sum of monomials $(-1)^k x^{2j-k}y^k$. Moving its two end terms to the left gives

$$
C_{2j}:=\rho a_{2j}+\frac w4\sum_{k=1}^{2j-1}(-1)^{k+1}a_k a_{2j-k}=M_{2j}.
$$

In particular the exact mixed defect is

$$
\rho(a_{2,\infty}-a_{2,n})+\frac w4(a_{1,\infty}^2-a_{1,n}^2)
=\frac13-M_{2,n}.
$$

The zeroth defect vanishes at every order. For conservative scattering the second-moment term disappears and positivity fixes $a_1=2\sqrt{M_2}$. In the continuum this is $2\sqrt3/3$. At general albedo the mixed identity alone does **not** determine $a_1$. Even one Gauss ordinate gives $a_1=2/(\sqrt3(1+\rho))$.

## The first nonzero error

Here $S_{2n}$ counts both signs. The full rule takes the positive half of $2n$-point Gauss–Legendre on $[-1,1]$ with weights summing to one on that half. The shifted rule takes $n$-point Gauss–Legendre directly on $[0,1]$ and mirrors it for transport. Define the signed defect as continuum minus discrete. The first missed order $p$ below refers to the combination $C_p$. Individual moments $a_p$ can differ earlier.

| Rule | Conservative $4/3-a_1^2$ | Full $p$ | Full defect in $C_p$ | Shifted $p$ | Shifted defect in $C_p$ |
|---|---|---:|---:|---:|---:|
| $S_2$ | full 0, shifted $1/3$ | 4 | $4/45$ | 2 | $1/12$ |
| $S_4$ | both 0 | 8 | $64/11025$ | 4 | $1/180$ |
| $S_6$ | both 0 | 12 | $256/693693$ | 6 | $1/2800$ |
| $S_8$ | both 0 | 16 | $16384/703956825$ | 8 | $1/44100$ |

Thus the conservative full first moment is exact already at $S_2$. The shifted first moment goes from $1$ to $2/\sqrt3$ at $S_4$ and stays there. The rational rule $(1/4,3/4)$ with weights $(11,13)/24$ also has $M_2=1/3$. Its weighted values $w_iH_i$ are $3-4/\sqrt3,4/\sqrt3-1$. Substitution verifies both nonlinear equations and the same first moment. A single ordinate at $2/3$ overshoots the target square by $4/9$.

To prove the table, for degree $d$ subtract the square of the monic Legendre node polynomial from $x^{2d}$. The remainder has degree at most $2d-1$ and is integrated exactly. The square vanishes at the nodes, so its integral is the missing amount. With probability normalisation, the Legendre squared norm is $1/(2d+1)$ and the leading coefficient is $2^{-d}\binom{2d}{d}$ on the full interval and $\binom{2d}{d}$ after shifting. Full even moments on the two halves coincide. Hence for every albedo the first misses are

$$
E_n=\frac{4^{2n}}{(4n+1)\binom{4n}{2n}^2},\qquad
\widetilde E_n=\frac1{(2n+1)\binom{2n}{n}^2}.
$$

The ratio from degree $d$ to $d+1$ for the full squared norm of the monic polynomial is $(d+1)^2/((2d+1)(2d+3))<1$, and the shifted ratio is one quarter of this. Both first misses therefore strictly decrease. Stirling's formula gives $E_n\sim\widetilde E_n\sim\pi/(2\cdot16^n)$. The order being compared moves with $n$.

## Absorbing media and the individual first moment

For $0<w<1$ there is a separate monotone law at **fixed** moment order. For the full Gauss family $a_{1,n}$ decreases strictly to $a_{1,\infty}$. We first give a finite algebraic expression, then compare it to the continuum. This part need not stay in a quadratic field.

Write $t_i=x_i^2$ and $w_i=\nu(\{x_i\})$ for a finite rule. Form

$$
D(X)=\prod_i(X-t_i),\qquad \frac{B(X)}{D(X)}=\sum_i\frac{w_i}{X-t_i},\qquad
J(X)=D(X)-wXB(X).
$$

Let $y_i$ be the positive square roots of the zeros of $J$. Then

$$
a_{1,n}=\frac{2\rho}{w}\left(\sum_i y_i-\sum_i x_i\right).
$$

Here are the full Gauss inputs. The [certificate](CERT.json) also gives both families in ascending coefficient order and rational enclosures for $w=3/4$.

| Rule | $D(X)$ | $B(X)$ |
|---|---|---|
| $S_2$ | $X-1/3$ | $1$ |
| $S_4$ | $X^2-6X/7+3/35$ | $X-11/21$ |
| $S_6$ | $X^3-15X^2/11+5X/11-5/231$ | $X^2-34X/33+1/5$ |
| $S_8$ | $X^4-28X^3/15+14X^2/13-28X/143+7/1287$ | $X^3-23X^2/15+383X/585-5053/75075$ |

For example $S_4$ gives

$$
a_{1,2}=\frac2w\left(
\sqrt{(18-11w)/21+2\rho\sqrt{3/35}}
-\rho\sqrt{6/7+2\sqrt{3/35}}\right).
$$

To see the factorisation set $k=w/2$ and

$$
F(z)=1-k\int\frac{zH(x)}{z+x}\,d\nu(x)
=\rho+k\int\frac{xH(x)}{z+x}\,d\nu(x).
$$

Multiplication and use of the equation for $H$ give

$$
F(z)F(-z)=1-w\int\frac{z^2}{z^2-x^2}\,d\nu(x).
$$

Indeed the symmetrised double term cancels the part of the linear term containing $H-1$, since

$$
\frac{x/(z^2-x^2)+y/(z^2-y^2)}{x+y}
=\frac{z^2-xy}{(z^2-x^2)(z^2-y^2)}.
$$

For the finite rule the product is $J(z^2)/D(z^2)$. The residues of $F$ at $-x_i$ are positive, so $F$ decreases between poles, with a zero between each consecutive pair and a final zero left of the leftmost pole since $F(-\infty)=\rho>0$. This accounts for all zeros. In ascending positive order $x_1<y_1<x_2<\cdots<x_n<y_n$. Comparing coefficients of $1/z$ in $F(z)=\rho\prod_i(z+y_i)/(z+x_i)$ gives the asserted moment formula. The leading coefficient of $J$ vanishes at $w=1$, where the conservative proof applies directly.

### Exact comparison with the continuum

On the imaginary axis define

$$
T_\nu(s)=|F(is)|^2=1-w\int\frac{s^2}{s^2+x^2}\,d\nu(x),\qquad
T_\infty(s)=1-ws\arctan(1/s)\quad(s>0).
$$

In the right half-plane $\Re F\ge\rho>0$. The principal logarithm of $F/\rho$ is analytic there and bounded near zero, since $|x/(z+x)|\le1$ there. At infinity it equals $ka_1/(\rho z)+O(|z|^{-2})$ uniformly. Integrate along the imaginary axis from $-iR$ to $iR$ and close clockwise on the right, indenting zero by a semicircle of vanishing radius. The outer arc contributes $-i\pi k a_1/\rho$ in the limit. By conjugacy the vertical integral is $i\int_0^\infty\log(T_\nu(s)/\rho^2)\,ds$. Thus the signed defect for **either** Gaussian convention is exactly

$$
a_{1,\infty}-a_{1,n}
=\frac{2\rho}{\pi w}\int_0^\infty
\log\frac{T_\infty(s)}{T_n(s)}\,ds.
$$

This specifies the continuum term without presuming algebraicity. For fixed $s>0$ both rules converge by polynomial approximation and positive normalised weights. The absolute integrand is bounded by $w\min(1,s^{-2})/\rho^2$, using $\rho^2\le T\le1$ and $0\le T-\rho^2\le w/s^2$. Dominated convergence gives the limit.

For strict order in the full family put $R_n=B_n/D_n$. Its expansion at infinity is $\sum_{j\ge0} M_{2j,n} X^{-j-1}$. The full rules of orders $n$ and $n+1$ agree through $j=2n-1$ and first differ by $E_n$ at $j=2n$. Multiplying the difference by the two monic denominators of total degree $2n+1$ leaves a polynomial tending to the constant $E_n$. Therefore

$$
R_{n+1}(X)-R_n(X)=\frac{E_n}{D_n(X)D_{n+1}(X)}.
$$

At $X=-s^2$ the denominator is negative. Since $T_n(s)=1+ws^2R_n(-s^2)$, $T_n$ decreases strictly, as does the individual first moment by the log formula. This also explains why the moving-order error occurs in a fixed-order comparison. The shifted rules agree to lower order in the squared variable. We claim only convergence there for $0<w<1$.

## Why the two defects behave differently

| Level | Bell direction | Half-space equation |
|---|---|---|
| L0 | Rational directions miss the optimum. | A finite rule can hit the continuum value. |
| L1 | The score leaves a squared difference of legs. | Symmetrisation leaves the rule's second moment. |
| L2 | The numerator is a nonzero integer square. | The conservative coefficient of $a_2$ vanishes. |
| L3 | Consecutive legs attain the lower bound. | Degree-two exactness suffices for $a_1$. |
| L4 | Descent classifies the equality heights. | The first missing polynomial norm compares successive full rules. |
| L5 | The arithmetic restriction concerns angles, while PSD concerns $r$. | The mixed identity survives absorption, while the individual first moment needs factorisation. |

## Prior work and status

The quantum bound is due to [Tsirelson (1980)](https://doi.org/10.1007/BF00417500). See [Popescu and Rohrlich (1994)](https://doi.org/10.1007/BF02058098) for the no-signalling comparison and [Conrad on Pythagorean triples](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/pythagtriple.pdf) for the consecutive-leg problem. The H-function belongs to S. Chandrasekhar, *Radiative Transfer* (Clarendon Press, 1950). See also [Kawabata on isotropic scattering](https://arxiv.org/abs/1611.10197) and the [NIST treatment of Gaussian quadrature](https://dlmf.nist.gov/3.5). N0 throughout. The all-order conclusions are mathematical arguments. The verifier checks the stated finite identities, sign enclosures and controls, without a numerical approximation to the continuum integral.
