# Which cavity spectra give linear or quadratic corrections to Planck energy?

**LPI-523 · Option B · Siege B2 · WEIGHTS=0**  
[Reproducible numerical tests](verify_siege_b2_unruh_cavity.py) · Internal thermal energy · Massless fields · Zero chemical potential

## Abstract

A perfectly conducting cube and ball both lose their surface term when the physical photon polarizations are counted. For a cube of side $\Theta$ and a ball of diameter $\Theta$, the first relative corrections are **$-15\pi\alpha^2$ and $-80\alpha^2$**, respectively. They suppress the thermal energy. Scalar Dirichlet and Neumann boundaries instead give opposite linear terms of magnitude $90\zeta(3)/\pi^2=10.96144454\ldots$ in both geometries.

The modular identity with coefficient $240$ applies to an evenly spaced spectrum with multiplicity $n^2$. The cubic torus has a different spectrum. Its positive-frequency Bose trace has a **$-240\pi\alpha^3$** term and a **positive** thermal quartic. Formal inclusion of the periodic scalar zero oscillator removes the cubic. The first reciprocal-lattice exponential is $-720\alpha e^{-1/\alpha}$. For the ball we specify a wave-trace subtraction, since even a fourth-order logarithm precedes the exponentially small contribution.

These are spectral theorems. Interpreting a relative energy as relative inertia is an additional postulate. Under the explicit unscreened circular-motion postulate in Section 7, all the gapped spectra fail a finite test on the [SPARC acceleration table](https://astroweb.case.edu/SPARC/RAR.mrt). None realizes either proposed linear-slope law at the prescribed sizes. The result places no model-independent bound on an unspecified horizon dynamics.

## 1. Observable and classification theorem

Write $a>0$ for the acceleration magnitude, $A=c^2/\Theta$, and $\alpha=A/a$. At the Unruh temperature define the reduced thermal length

$$
k_BT_U=\frac{\hbar a}{2\pi c},\qquad
\ell_T=\frac{\hbar c}{k_BT_U}=2\pi\Theta\alpha.
$$

For wavenumbers $k_j>0$ counted with multiplicity let

$$
 f_B(x)=\frac{x}{e^x-1},\qquad f_F(x)=\frac{x}{e^x+1},\qquad
 U_{\rm th}=k_BT\sum_j f(\ell_T k_j),\qquad
 \mathcal R=\frac{U_{\rm th}}{U_{\rm bulk}} .
$$

The numerator is the excitation energy above the vacuum. Pressure, entropy, flux, free energy and a detector response have different weights. In spatial dimension $d$, with $g$ bulk degrees of freedom and volume $V_d$,

$$
 \frac{U_{\rm bulk,B}}{k_BT}=\frac{gV_d I_d}{(2\pi\ell_T)^d},\qquad
 I_d=\int_{\mathbb R^d} f_B(|x|)\,d^dx
 =|\mathbb S^{d-1}|\Gamma(d+1)\zeta(d+1).
$$

Thus $I_1=\pi^2/3,\ I_2=4\pi\zeta(3),\ I_3=4\pi^5/15$. Per bosonic degree of freedom the three-dimensional bulk energy is $V\pi^2(k_BT)^4/[30(\hbar c)^3]$. For Fermi statistics multiply the bulk by $1-2^{-d}$. The continuum normalization uses the **same** bulk multiplicity as the discrete problem.

Use the same physical length $L=\Theta$ for the circumference, side or interval, and $R=\Theta/2$ for the radius. The letter $h$ below always means the spacing in the **dimensionless argument of the Planck exponential**. The following conversions fix every factor of $2\pi$.

| Spectrum | Dimensionless scale | At the chosen size |
|---|---|---|
| Periodic $S^1,T^3$ | $p=2\pi\ell_T/L$ | $4\pi^2\alpha$ |
| Interval or cube | $u=\pi\ell_T/L$ | $2\pi^2\alpha$ |
| Interior ball | $b=\ell_T/R$ | $4\pi\alpha$ |

For other sizes replace $\alpha$ in the formulas by $\Theta\alpha/L$ or $\Theta\alpha/(2R)$ as appropriate. The interval is genuinely one dimensional. Parallel plates with a continuous transverse momentum would be a different spectrum.

**Theorem 1.** For these spectra let
$\mathcal R=1+c_1\alpha+c_2\alpha^2+c_3\alpha^3+o(\alpha^3)$,
$S=90\zeta(3)/\pi^2$, and $Q=e^{-1/\alpha}$. The last column gives a leading equivalent of the exponential contribution after the algebraic part is separated as in Sections 2–5. It is **not** the error after cubic truncation. Primes keep only positive frequencies. A “full” scalar row inserts the limiting Bose weight $f_B(0)=1$ once.

| Geometry and field | $c_1$ | $c_2$ | $c_3$ | Leading exponential |
|---|---:|---:|---:|---:|
| $S^1$ scalar, periodic, prime | $-12$ | $4\pi^2$ | $0$ | $-24Q$ |
| $S^1$ scalar, periodic, full | $0$ | $4\pi^2$ | $0$ | $-24Q$ |
| Interval scalar, D or N prime | $-6$ | $\pi^2$ | $0$ | $-24Q^2$ |
| Interval scalar, N full | $6$ | $\pi^2$ | $0$ | $-24Q^2$ |
| $T^3$ scalar, periodic, full | $0$ | $0$ | $0$ | $-720\alpha Q$ |
| $T^3$ scalar prime or two transverse photon polarizations | $0$ | $0$ | $-240\pi$ | $-720\alpha Q$ |
| $T^3$ spatially periodic Weyl (2) or Dirac (4), Fermi | $0$ | $0$ | $0$ | $+(1440/7)\alpha Q^{1/2}$ |
| Cube scalar D | $-S$ | $15\pi$ | $-30\pi$ | $-360\alpha Q^2$ |
| Cube scalar N prime | $S$ | $15\pi$ | $-210\pi$ | $-360\alpha Q^2$ |
| Cube scalar N full | $S$ | $15\pi$ | $30\pi$ | $-360\alpha Q^2$ |
| Cube PEC, TE + TM | $0$ | $-15\pi$ | $60\pi$ | $-360\alpha Q^2$ |
| Ball scalar D | $-S$ | $40$ | $-30$ | $+360\alpha Q^2$ |
| Ball scalar N prime | $S$ | $40$ | $-1230$ | $+360\alpha Q^2$ |
| Ball scalar N full | $S$ | $40$ | $210$ | $+360\alpha Q^2$ |
| Ball PEC, TE + TM | $0$ | $-80$ | $450$ | $+360\alpha Q^2$ |
| Control spectrum $k_n=n\pi/L$, multiplicity $n^2$, Bose | $0$ | $0$ | $0$ | $+240Q^2$ |

Here D and N denote Dirichlet and Neumann conditions. All rows except the explicitly marked Fermi row are Bose. For a change of statistics at fixed spectrum, the exact transformation in Section 6 completes the table. The scalar surface coefficient involves $\zeta(3)$ because the surface samples a two-dimensional thermal moment. Requiring only rational numbers and powers of $\pi$ would discard this moment.

**Zero modes.** The massless scalar constant coordinate is a free coordinate. Its trace can require a volume prescription. Removing it and taking the zero-frequency limit of a massive harmonic oscillator are different operations. If a prescription assigns $w k_BT$ to this sector, interpolate between prime and full by weight $w$ (a free quadratic momentum alone would give $w=1/2$). No propagating transverse photon at $k=0$ is counted. Global electric flux or holonomy sectors would require separate quantization. A fermion at zero energy contributes zero energy. These choices explain why some periodic rows first differ at order $d$.

## 2. Exact flat-lattice identity

Put $P_d(h)=\sum_{n\in\mathbb Z^d} f_B(h|n|)$, $P_0=1$, and $B_d=h^dP_d/I_d$. Let $Z_d(s)=\sum_{v\ne0}|v|^{-2s}$ and $X=4\pi^2/h$. The Fourier transform uses $e^{-i\xi\cdot x}$. For $d=1,2,3$ the full identity is

$$
 B_d=1+H_d+W_d,\qquad
 H_d=\frac{C_d}{I_d}\left(\frac{h}{2\pi}\right)^{d+1}
 Z_d((d+1)/2),\qquad (C_1,C_2,C_3)=(1,\pi,4\pi),
$$
$$
 W_d=-\frac{2}{I_d}\sum_{v\ne0}\sum_{m\ge1}
 (2\pi m)^2 Y_d(2\pi m,2\pi|v|/h),
 \qquad
 (Y_1,Y_2,Y_3)(a,k)=
 \left(\frac{\pi}{a}e^{-ak},\,2\pi K_0(ak),\,\frac{2\pi^2}{k}e^{-ak}\right).
 \tag{1}
$$

**Proof.** The partial fraction expansion of $\coth$ gives
$$
 f_B(r)=1-r/2+2\sum_{m\ge1}\frac{r^2}{r^2+(2\pi m)^2}.
$$
This converges in tempered distributions by domination against Schwartz functions. Away from zero Fourier frequency, the transform of each fraction is $-a^2Y_d(a,k)$. Indeed the Gaussian integral for $(r^2+a^2)^{-1}$ gives $\int_0^\infty(\pi/t)^{d/2}e^{-a^2t-k^2/(4t)}dt$. The transform of $-r/2$ there is $C_d k^{-d-1}$, obtained by integrating $(e^{-tr^2}-1)t^{-3/2}/(4\sqrt\pi)$. Test first off the origin so that constant distributions in position contribute nothing. The transformed pole sums converge locally with all derivatives there. At zero Fourier frequency integrate $f_B$ itself to obtain $I_d$. The periodization is continuous and the computed Fourier coefficients are absolutely summable, so its Fourier series at zero proves (1). This argument avoids differentiating the cusp at the lattice origin.

The shortest reciprocal vectors have multiplicity $2d$. With $K_0(x)\sim\sqrt{\pi/(2x)}e^{-x}$, their $m=1$ contributions are

$$
 -24e^{-X},\qquad -\frac{16\pi^2}{\zeta(3)}K_0(X),\qquad
 -\frac{180h}{\pi^2}e^{-X}.
 \tag{2}
$$

In dimensions two and three the next length is $\sqrt2$ and in dimension one the next product $m|v|$ is 2. Polynomial growth of shell counts and exponential damping justify the leading equivalents. For example, $K_0(x)=\int_0^\infty e^{-x\cosh t}dt\le\sqrt{\pi/(2x)}e^{-x}$. There is no uncomputed power series in (1).

### 2.1 Interval, circle and the weight-two anomaly

For the prime circle use $P_1(p)-1$. For D or N prime on the interval use $(P_1(u)-1)/2$, and for N full use $(P_1(u)+1)/2$. The normalization removes the factor $1/2$. In the common spacing $h$, the prime ratio is
$$
 \frac{6h^2}{\pi^2}\sum_{n\ge1}\frac{n}{e^{nh}-1}
 =1-\frac{3h}{\pi^2}+\frac{h^2}{4\pi^2}
 -24\sum_{m\ge1}\frac{m}{e^{mX}-1}.
 \tag{3}
$$
This follows by summing (1) over nonzero integers and using $Z_1(1)=\pi^2/3$. Equivalently $E_2(-1/\tau)=\tau^2 E_2(\tau)+6\tau/(\pi i)$ at $\tau=ih/(2\pi)$ gives exactly the linear shift. Euler–Maclaurin gives the same endpoint terms from $f_B(0)=1$ and $f'_B(0)=-1/2$. All subsequent odd derivatives vanish because $f_B(x)+x/2$ is even. In a heat trace the corresponding identity is $\sum_{n\in\mathbb Z}e^{-\pi t n^2}=t^{-1/2}\sum_{m\in\mathbb Z}e^{-\pi m^2/t}$.

### 2.2 The true three-torus and the modular control

In a periodic cube $k_n=(2\pi/L)|n|$. The first two nonzero frequencies in units of $2\pi c/L$ are 1 and $\sqrt2$, with multiplicities 6 and 12 per polarization. The normalized Bose result, with zero weight $w$, is exactly
$$
 \mathcal R_{T^3}=1-(1-w)\frac{p^3}{I_3}
 +\frac{15 Z_3(2)}{16\pi^8}p^4
 -\frac{30p}{\pi^2}\sum_{v\ne0}\sum_{m\ge1}
 \frac{m^2}{|v|}e^{-4\pi^2m|v|/p}.
 \tag{4}
$$
The thermal quartic is $+240 Z_3(2)\alpha^4$, with $Z_3(2)=16.53231595976166964389270459288785174\ldots$. A prime photon trace has two copies in both numerator and denominator, so $w=0$ gives the same ratio as a prime scalar.

By comparison the control used in the earlier discovery map has
$$
 \mathcal R_{\rm ladder}(h)=\frac{15h^4}{\pi^4}\sum_{n\ge1}\frac{n^3}{e^{nh}-1}
 =1-\frac{h^4}{16\pi^4}+240\sum_{m\ge1}\frac{m^3}{e^{mX}-1}.
 \tag{5}
$$
For a direct proof, the one-dimensional transform of $f_B(|x|)$ away from zero is $F(k)=k^{-2}-\pi^2\operatorname{csch}^2(\pi k)$ by (1). Transform $x^2 f_B(|x|)$ by $-F''$ and normalize by its integral $2\pi^4/15$. The $-6/k^4$ tail and the twice differentiated geometric series yield (5). This is also the weight-four transformation of $E_4(\tau)=1+240\sum_{n\ge1}n^3/(e^{nh}-1)$. The modular identity is exact. Its multiplicity assumption cannot be substituted for the lattice shell count. Even (5) retains a thermal quartic before the vacuum is restored.
## 3. Rectangular cavities and the photon polarization count

In a cube all $P_j$ in this section use spacing $u$. Reflection in each coordinate gives, for a scalar with $\eta=-1$ (D) or $+1$ (N full),

$$
 D_\eta=\tfrac18(P_3+3\eta P_2+3P_1+\eta P_0).
 \tag{6}
$$

Here $D_\eta$ denotes the raw trace in units of $k_BT$. In one variable the positive half-line is $(\sum_{\mathbb Z}-\mathrm{ev}_0)/2$ on even functions and the nonnegative one uses the plus sign. Multiply the three operators to prove (6). Subtract $P_0$ from $D_+$ for N prime. The scalar bulk is $I_3/(8u^3)$.

For the electric field the $x$ component has a cosine in $x$ and sines in $y,z$, with cyclic permutations for the other components. These satisfy vanishing tangential field. With all indices positive, transversality imposes one linear relation on three amplitudes. With exactly one zero, only the component along that axis survives, already transverse. With two or three zeros no electric mode survives. Equivalently there are TE and TM branches with respect to a chosen axis, with only one allowed branch on the coordinate faces of the index octant. Hence

$$
 D_{\rm PEC}=2D_-+\tfrac34(P_2-2P_1+P_0)
            =\tfrac14(P_3-3P_1+2P_0).
 \tag{7}
$$

This proves **exact cancellation of the entire two-dimensional trace**. The bulk is $I_3/(4u^3)$. Counting two polarizations for every nonnegative triple, including axes, would change the model.

For completeness put $s=-1,+1,0$ for D, N, PEC, $e_s=1,1,-1$ respectively, and $k_s=-1,1,2$ respectively, changing $1$ to $-7$ for N prime. Substituting (1) gives an exact result with $B_j=B_j(u)$,

$$
 \mathcal R_s=B_3+3s\,u\frac{I_2}{I_3}B_2
       +3e_s u^2\frac{I_1}{I_3}B_1+k_s\frac{u^3}{I_3}.
 \tag{8}
$$

The bulk pieces give the first three coefficients in the table. Each $H_j$ contributes at relative order four. The full quartic is obtained by substituting $H_j$ for $B_j$ in the first three terms of (8). With the same substitution of $W_j$ one obtains the exact exponential part. Its first shell includes terms proportional to $u e^{-X},\,uK_0(X),\,u^2 e^{-X}$, with $X=4\pi^2/u$. Thus the volume term dominates even when the surface term does not cancel. The PEC quadratic comes from the negative one-dimensional term, a geometric edge effect. It is independent of the scalar zero-mode convention.

For side lengths $L_i$ the same proof uses $P_J=\sum_{n\in\mathbb Z^J} f_B((\sum_{i\in J}u_i^2 n_i^2)^{1/2})$, $u_i=\pi\ell_T/L_i$. Replace $3P_2$ and $3P_1$ in (6)–(7) by the sums over coordinate pairs and singletons. Divide by the same bulk expressions with $u^3$ replaced by $u_1u_2u_3$. In (1) the reciprocal length is $2\pi(\sum_{i\in J}v_i^2/u_i^2)^{1/2}$ and the Jacobian is $\prod_{i\in J}u_i^{-1}$. This gives the entire orthogonal-box extension without a smooth-wall approximation at edges.

## 4. Ball heat trace and the missing monopoles

Use unit-radius eigenvalues $x=kR$ and $\tau$ for heat time. Write
$$
 K(\tau)=\sum e^{-\tau x^2}\sim\sum_{j\ge0} d_j\,\tau^{(j-3)/2}.
$$
Thus in the alternative convention $(4\pi\tau)^{-3/2}\sum a_{j/2}\tau^{j/2}$ one has $a_{j/2}=(4\pi)^{3/2}d_j$ on the unit ball. Restore $R^{3-j}$ for dimensionful heat time. The table below uses one copy of each oscillator. The N heat row includes its constant eigenfunction.

| Interior boundary condition | $d_0$ | $d_1$ | $d_2$ | $d_3$ | $d_4$ |
|---|---:|---:|---:|---:|---:|
| Scalar D | $1/(6\sqrt\pi)$ | $-1/4$ | $1/(3\sqrt\pi)$ | $-1/48$ | $-2/(315\sqrt\pi)$ |
| Scalar N full | $1/(6\sqrt\pi)$ | $1/4$ | $1/(3\sqrt\pi)$ | $7/48$ | $2/(9\sqrt\pi)$ |
| Maxwell PEC | $1/(3\sqrt\pi)$ | $0$ | $-4/(3\sqrt\pi)$ | $5/8$ | $-16/(315\sqrt\pi)$ |

**Derivation.** Use the scalar local heat invariants of [Vassilevich, Eqs. 5.29–5.33](https://arxiv.org/pdf/hep-th/0306138#page=51), also computed for balls by [Bordag et al.](https://arxiv.org/abs/hep-th/9503023). In the inward convention the second fundamental form has trace 2 and squared norm 2. The Robin condition $(\partial_{\rm out}+\rho)\phi=0$ uses inward parameter $-\rho$. The volume gives $d_0=V/(4\pi)^{3/2}$ and area gives $d_1=\pm |\partial B|/(16\pi)$, negative for D. For Robin the remaining first coefficients are
$$
 d_2=\frac{1/3-\rho}{\sqrt\pi},\qquad
 d_3=\frac{13(2)^2+2(2)-96\rho(2)+192\rho^2}{384}
     =\frac7{48}-\frac{\rho}{2}+\frac{\rho^2}{2}.
$$
For D the curvature coefficient $d_2$ is the $\rho=0$ value and $d_3=[-7(2)^2+10(2)]/384$. Removing the N zero mode subtracts one from $d_3$ only.

The transverse vector spherical harmonics are generated by $\mathbf M_{\ell m}=\nabla\times(\mathbf r\,j_\ell(kr)Y_{\ell m})$ and $\mathbf N_{\ell m}=k^{-1}\nabla\times\mathbf M_{\ell m}$. Their tangential electric components at $R$ are proportional to $j_\ell(x)$ and $(xj_\ell(x))'/x$, respectively. Hence for every $\ell\ge1$ the TE roots satisfy $j_\ell(x)=0$, and TM satisfies $(xj_\ell(x))'=0$, each with multiplicity $2\ell+1$. The latter is scalar Robin with $\rho=1$. The monopole generates neither vector family. In the two scalar auxiliary problems the $\ell=0$ roots are $n\pi$ and $(n-\tfrac12)\pi$, $n\ge1$. Therefore the exact subtraction is
$$
 K_{\rm PEC}=K_D+K_{\rho=1}-\sum_{n\ge1}e^{-\tau(n\pi/2)^2},\qquad
 \sum_{n\ge1}e^{-\tau(n\pi/2)^2}
 =\frac1{\sqrt{\pi\tau}}-\frac12+
 \frac2{\sqrt{\pi\tau}}\sum_{n\ge1}e^{-4n^2/\tau}.
 \tag{9}
$$
This gives $d_1=0$, $d_2=(1/3-2/3-1)/\sqrt\pi$, and $d_3=-1/48+7/48+1/2=5/8$. Substituting the unit sphere into [Bernasconi, Graf and Hasler, Theorem 1](https://arxiv.org/pdf/math-ph/0302035#page=3) independently gives the entire PEC row including $d_4$. The smooth-wall cancellation is the electromagnetic result of [Balian and Bloch, Part II (1971)](https://doi.org/10.1016/0003-4916(71)90286-7). Equation (7) handles the nonsmooth cube separately.

### From heat to thermal energy

For the positive spectrum let $Z_x(s)=\sum x^{-s}$. Mellin inversion for $\sigma>3$ gives
$$
 \mathcal U_B(b)=\sum f_B(bx)
 =\frac1{2\pi i}\int_{\Re s=\sigma}\Gamma(s+1)\zeta(s+1) Z_x(s)b^{-s}\,ds .
 \tag{10}
$$
The heat Mellin transform $\Gamma(s/2)Z_x(s)$ gives residues $2d_j$ at $s=3-j$. Subtracting the zero mode before this transform is essential. At $s=0$ the gamma pole gives $Z_x(0)=d_3^{\prime}$, the prime heat constant. Shifting the contour is justified by subtracting sufficiently many small-time heat terms in the Mellin integral. The continued product $\Gamma(s/2)Z_x(s)$ then has polynomial bounds on fixed vertical strips off its poles, and the remaining gamma quotient decays exponentially. Residues give
$$
 \mathcal U_B=
 \frac{4\pi^4 d_0}{15\sqrt\pi\, b^3}
 +\frac{4\zeta(3)d_1}{b^2}
 +\frac{\pi^2 d_2}{3\sqrt\pi\,b}
 + d_3^{\prime}
 -\frac{d_4}{2\sqrt\pi}\,b\log b+O(b).
 \tag{11}
$$
Indeed $\operatorname{Res}_{-1} Z_x=-d_4/\sqrt\pi$ and $\zeta(0)=-1/2$, giving a double pole in (10). Add a prescribed zero energy in units of $k_BT$ afterwards. Dividing by $g C/b^3$ with $C=2\pi^3/45$ and $g=1$ or 2 gives the ball rows, including the relative logarithm $-d_4 b^4\log b/(2gC\sqrt\pi)$. In particular the PEC ratio is
$$
 1-\frac5{\pi^2}b^2+\frac{225}{32\pi^3}b^3+O(b^4|\log b|)
 =1-80\alpha^2+450\alpha^3+O(\alpha^4|\log\alpha|).
$$
The cubic in a smooth ball is a heat invariant with possible mode subtractions. No literal corners are present.

## 5. What the first exponential means in a ball

An algebraic asymptotic series is unchanged by adding $D e^{-\kappa/b}$. A claim about an exponential after subtraction requires a prescription. The following one uses the first positive singularity of the cosine trace. It gives an exact split of the real thermal trace, with a leading equivalent for the specified part. It does not assume convergence or Borel summability of the heat series.

**Diameter lemma.** For the unit ball put $W(t)=\sum_x\cos(tx)$ as an even distribution, including the multiplicities. In a neighborhood of $t=4$, per scalar D, N or Robin $(\rho=1)$,
$$
 W(t)=-\tfrac12\delta'(t-4)+D_\rho\delta(t-4)+O(1+|\log|t-4||),
 \tag{12}
$$
where the last term denotes a locally integrable function and $D_\rho$ need not be evaluated. For PEC the leading coefficient is $-1$, twice the scalar one.

**Proof.** The [Guillemin–Melrose boundary Poisson relation](https://doi.org/10.1002/9781119107682.ch4) localizes the singular trace to returning rays. The unit-ball billiard conserves angular momentum and each nonradial ray lies in a plane. Closed polygons have lengths $2v\sin(\pi w/v)$ for $1\le w\le v/2$. The shortest is the two-bounce diameter, length 4. For $v\ge3$ the length is at least $3\sqrt3$, and a gliding great circle has length $2\pi$. Thus near 4 one may localize to $\nu/x$ small, $\nu=\ell+1/2$. One precise localization is to take the trace with a rotation inserted, as a distribution in time and the rotation. At time 4 and identity rotation the group covector of a returning ray is its angular momentum, zero for a diameter. A smooth joint frequency cutoff in $( -\Delta_{SO(3)}+1/4)/D_t^2$ equal to one near zero therefore changes the trace by a smooth function there. The rotation Casimir has eigenvalue $\ell(\ell+1)$. Restriction back to the identity gives a cutoff $\chi((\nu/x)^2)$ supported, say, in $\nu/x<1/10$.

Here are details of the principal calculation for this family, which is degenerate as a set of isolated orbits. Define $z=\nu/x$ and $F_0(z)=\sqrt{1-z^2}-z\arccos z$. The unwrapped radial zero phase, with zeros at integer multiples of $\pi$, is
$$
 \phi=x F_0(z)+\pi/4+\sigma +a(z)/x+O_{\rm sym}(x^{-2}),\qquad
 \sigma=0\ \text{(D)},\quad \pi/2\ \text{(N or Robin)} .
$$
For D take the argument of the outgoing Hankel function plus $\pi/2$. For N or Robin take the corresponding derivative combination, whose principal multiplier has phase $\pi/2$. The uniform symbol expansion follows by stationary phase in the [Hankel integral, DLMF 10.9](https://dlmf.nist.gov/10.9). In the shifted representation the phase in the exponential is $i\cosh t-zt$ with prefactor $e^{-i\pi\nu/2}$. The contour $t=s+i(\arctan s-\arcsin z)$ passes through the saddle at $s=0$. The real part is
$-\sinh s\,\sin(\arctan s-\arcsin z)-zs$.
It is bounded above by $-c s^2$ locally uniformly for small $|z|$ and decreases to negative infinity at both ends. For example factor $-\sinh s/\sqrt{1+s^2}$ to compare $s\sqrt{1-z^2}$ to the correction $z(1-s\sqrt{1+s^2}/\sinh s)$, whose absolute value is smaller for $0<|s|$ and $|z|<1/10$. This yields differentiable expansions to arbitrary order. After removing the linear order phase $-\pi\nu/2$, reflection of the order of the Hankel function makes the correction even in $z$. In particular $a$ is smooth, even and real.

Poisson summation of the zero comb in the radial quantum number gives density
$\sum_{\nu>0} 2\nu\,\chi\,\phi_x\sum_{p\in\mathbb Z}e^{2ip\phi}/\pi$, where $\phi_x$ is at fixed $\nu$. Since $\phi_x=\sqrt{1-z^2}+O(x^{-2})$, only $p=\pm2$ can contribute near times $\pm4$. The other terms are smooth there by repeated nonstationary integration in $x$ with the cutoff, gaining inverse powers of $x$ and of the nonresonant index. For $p=2$ the factor $e^{-2\pi i\nu+i\pi+4i\sigma}=1$ on the half-grid. After removing it, apply half-grid Poisson summation in $\nu$. The zero angular harmonic, omitting $e^{4ix}/\pi$, has leading term
$$
 x\int_0^\infty e^{2iw}dw=ix/2,\qquad w=\nu^2/x,
$$
with the integral Abel regularized. Indeed $4x F_0(z)=4x-2\pi\nu+2\nu^2/x+\nu^4/(6x^3)+\cdots$. Equivalently this is endpoint stationary phase in $z^2$, whose phase derivative at zero is 2. The next term is real since the order-one integrand is $e^{2iw}(-w/2+iw^2/6+4ia(0))$. All nonzero angular harmonics have phase derivative bounded away from zero by a constant times the harmonic number. Their amplitude vanishes linearly at zero. Two integrations by parts give a real endpoint term of order $O(m^{-2})$ for harmonic $m\ne0$, and further integrations give a summable order $-1$ symbol remainder. Smooth cutoffs remove the far endpoint. These estimates persist under symbol differentiation after factoring out $e^{4ix}$.

Combining conjugate harmonics gives $-x\sin(4x)/\pi$ plus a real constant times $\cos(4x)$ and oscillatory symbols of order $-1$. The cosine transform gives (12), using $\int_0^\infty x\sin(xy)dx=-\pi\delta'(y)$. A symbol of order $-1$ gives at most a local logarithm by splitting the integral at $x=1/|t-4|$ and integrating by parts beyond it. The removed monopole union in (9) has only delta atoms and a constant in its cosine trace. It cannot alter the derivative coefficient. This also explains the sign in the spherical diameter term of [Brack et al., Appendix D](https://epub.uni-regensburg.de/1709/1/brack3.pdf#page=24).

**Exact subtraction and thermal coefficient.** Pairing $W$ with $F$ from Section 2 gives $\mathcal U_B=(2\pi b)^{-1}\langle W,F(t/b)\rangle$ on the whole line. This formula can be read with smooth cutoffs tending to infinity. The kernel and its successive derivatives are integrable, which controls the spectral series by integration by parts. At $t=0$ use the smooth combined kernel, never the two poles separately. Define $W_{\ge4}$ by retaining the atoms at 4, restricting the locally integrable remainder to the right, and keeping the entire trace for $t>4$. Define
$$
 J(b)=-\frac{\pi}{b}\left\langle W_{\ge4},\operatorname{csch}^2(\pi t/b)\right\rangle,\qquad
 \mathcal U_{\rm bg}=\mathcal U_B-J .
 \tag{13}
$$
Equivalently the background uses the entire kernel before the first return and only its $1/k^2$ part thereafter, counting both time directions. This specifies where all algebraic terms and any smooth pre-return contribution go. For each polarization the derivative atom contributes
$$
 \frac{\pi^2}{b^2}\operatorname{csch}^2(4\pi/b)\coth(4\pi/b)
 \sim\frac{4\pi^2}{b^2}e^{-8\pi/b}.
$$
The delta contributes $O(b^{-1}e^{-8\pi/b})$ and the integrable part $O((1+|\log b|)e^{-8\pi/b})$. Away from the first return the tempered trace acts on an exponentially smaller test function. Consequently
$$
 \frac{J}{gC/b^3}=\frac{90}{\pi} b\, e^{-8\pi/b}(1+O(b))
 =360\alpha e^{-2/\alpha}(1+O(\alpha)).
$$
This is the first positive-length wave contribution for the stated split. A different assignment of exponentially small functions between background and remainder need not preserve a bare remainder coefficient. The derivative atom itself is a spectral invariant.
