# Exact series, size potentials, quantum frames, and heat balances

The exponential polarizable-vacuum metric first differs from Schwarzschild light bending at the second order in inverse impact parameter. In extra-dimensional size potentials, a cubic and a quartic term give different windows for a positive local minimum. The other sections verify finite algebraic identities and distinguish heat released during erasure from entropy generated during erasure.

The primary verifier, `verify_pv_kk_audit.py`, computes certificates by series composition, polynomial identities, and exact algebra. The independent oracle, `independent_oracle.py`, recomputes them by Lagrange inversion, discriminants, and direct orbit tables.

They share the mathematical inputs and certificate format. Each implements its own derivation code and checks; both trust the same interpreter, `Fraction`, and `json` modules.

## 1. The exponential metric

Use signature $(-+++)$, $G=c_0=1$, and $M>0$. With $u=M/r$, the polarizable-vacuum (PV) metric is

$$
ds^2=-e^{-2u}dt^2+e^{2u}(dr^2+r^2d\Omega^2).
$$

Puthoff presented the PV approach as a way to describe weak-field effects using an effective refractive index. The approach descends from Dicke's 1957 scalar-tensor antecedent, and the exponential metric in isotropic coordinates was studied by Papapetrou in 1954 and by Yilmaz in 1958. The comparison here treats the exponential metric as a specified spacetime. [Puthoff, 2002](https://doi.org/10.1023/A:1016011413407)

### Redshift and radial speed

The areal radius is defined by the sphere area $4\pi R^2$. For PV, $R=r e^u$. Write $U=M/R$. On the branch connected to spatial infinity, $U=u e^{-u}$ gives $u=-W_0(-U)$. Here $W_0$ is the Lambert function branch with $W_0(0)=0$.

Time is normalised at infinity. The lapse $G_{\rm geo}=\sqrt{-g_{tt}}$ is the ratio of received to emitted frequency for a photon sent from a static clock to infinity. Lagrange inversion of $u=Ue^u$ gives

$$
[U^n]u=\frac{n^{n-1}}{n!},\qquad
[U^n]e^{-u}=-\frac{(n-1)^{n-1}}{n!},\qquad n\ge 1.
$$

The second formula uses $0^0=1$ at $n=1$. Comparing with $G_{\rm geo}^{\rm GR}=\sqrt{1-2U}$ at the same areal radius gives

$$
G_{\rm geo}^{\rm PV}-G_{\rm geo}^{\rm GR}
=-\frac{U^3}{6}-\frac{U^4}{2}-\frac{151U^5}{120}-\frac{109U^6}{36}
+O(U^7).
$$

The comparison holds on the outer PV branch, where $U\le 1/e$ keeps $W_0$ real, and against the static GR lapse, which requires $U<1/2$.

In the respective isotropic charts, use the same $u=M/r$. Solving $ds^2=0$ for radial coordinate speed gives $e^{-2u}$ for PV and $(1-u/2)/(1+u/2)^3$ for Schwarzschild. Restoring $c_0$ gives

$$
\frac{c_{\rm coord}^{\rm PV}-c_{\rm coord}^{\rm GR,iso}}{c_0}
=-\frac{u^2}{4}+\frac{2u^3}{3}-\frac{43u^4}{48}+O(u^5).
$$

The comparison depends on the isotropic coordinates. A local static observer measures the same speed $c_0$ in either metric.

### Photon sphere and all orders of deflection

Let $b=J/E$ be the impact parameter of an equatorial null ray, where $J$ and $E$ are its conserved angular momentum and energy. The PV turning-point equation is $b=r e^{2M/r}$. Its derivative $e^{2u}(1-2u)$ changes sign from negative to positive at $r=2M$. The unstable circular null orbit has $R_{\rm ph}=2\sqrt e M$ and $b_c=2eM$.

For an isotropic optical index $n(r)$ put $\rho=r n(r)$ and $y=M/\rho$. A scattering ray from infinity turns on the outer branch at $\rho=b$. Angular momentum conservation gives $d\varphi=b\,dr/(r\sqrt{\rho^2-b^2})$ on the outgoing leg.

Set $\rho=b/\sin\theta$ and $u_b=M/b$. Since $r=\rho/n$, the differential satisfies $d\ln r/d\ln\rho=1+y\,d\ln n/dy$. Subtracting the straight angle from both legs gives

$$
\hat\alpha(b)=2\int_0^{\pi/2}
\left[y\frac{d\ln n}{dy}\right]_{y=u_b\sin\theta}\,d\theta.
$$

In PV, $n=e^{2u}$ and $u=y e^{2u}$. Lagrange inversion gives $k[y^k](2u)=(2k)^k/k!$, so

$$
\hat\alpha_{\rm PV}(b)=2\sum_{k\ge 1}\frac{(2k)^k}{k!} I_k\,u_b^k,\qquad
I_k=\int_0^{\pi/2}\sin^k\theta\,d\theta .
$$

Integration by parts gives $I_k=(k-1)I_{k-2}/k$ with $I_0=\pi/2$ and $I_1=1$. Odd coefficients are rational and even coefficients are rational multiples of $\pi$.

Stirling's formula applied to the Lagrange factor $(2k)^k/k!$ gives radius $1/(2e)$ in $u_b$; the $k^{-1/2}$ decay of $I_k$ only sets the $1/k$ endpoint behaviour. The series converges uniformly under the integral for each $b>b_c$. At $b=b_c$ its terms are asymptotic to a positive constant times $1/k$.

For any index with $n(0)=1$, the same inversion gives $k[y^k]\ln n=[u^k]n(u)^k$. In Schwarzschild isotropic coordinates $n=(1+u/2)^3/(1-u/2)$, so the coefficient is a finite binomial sum. This recovers the standard Schwarzschild expansion in $M/b$. [Keeton and Petters, 2005](https://doi.org/10.1103/PhysRevD.72.104006)

| Order in $u_b$ | PV coefficient | Schwarzschild coefficient | Relative PV excess |
|---|---:|---:|---:|
| 1 | $4$ | $4$ | $0$ |
| 2 | $4\pi$ | $15\pi/4$ | $1/15$, or $20/3$ percent |
| 3 | $48$ | $128/3$ | $1/8$, or $25/2$ percent |

The proof gives the formula at every order. The engines compare finite coefficient lists through order eight. The comparison concerns the specified metrics at equal impact parameter. Observational fit is outside its scope.

### Stress and the radial null energy condition

Take Cartesian isotropic spatial coordinates. The static lapse is $N=e^{-u}$ and the spatial metric is $h=e^{2u}\delta$. Away from $r=0$, $u=M/r$ is harmonic in the flat spatial coordinates. The static Ricci formula and conformal spatial Ricci formula give $R_{tt}=-e^{-4u}\Delta u$ and $R_{ij}=-\delta_{ij}\Delta u-2\partial_i u\,\partial_j u$.

In mixed components this is $R^\mu{}_\nu=\operatorname{diag}(0,-2,0,0)f$, where $f=M^2 e^{-2u}/r^4$. The Einstein tensor is $G^\mu{}_\nu=\operatorname{diag}(1,-1,1,1)f$. In the certificate the Ricci polynomials use the common factor $e^{-2u}/r^2$, so their radial component is $-2u^2$.

Under the Einstein equations the effective stress has $\rho=p_r=-f/(8\pi)$ and $p_t=f/(8\pi)$. A radial null vector probes $\rho+p_r=-2f/(8\pi)<0$. A massless scalar $\phi=u/\sqrt{4\pi}$ with a reversed kinetic sign gives this stress and satisfies $\Box_g\phi=0$ by $\Delta u=0$.

The areal radius has a throat at $r=M$, where $R=eM$. The wormhole interpretation and the nonzero source concern the exponential metric under the Einstein equations. [Boonserm, Ngampitipan, Simpson and Visser, 2018](https://arxiv.org/abs/1805.03781)

## 2. Kaluza–Klein size potentials in Einstein frame

Let two internal dimensions have overall size $L>0$, with other fields fixed. Their volume factor scales as $L^2$. The four-dimensional Weyl rescaling that fixes the Einstein curvature coefficient contributes $L^{-4}$ to the potential, so a six-dimensional density proportional to $L^{-p}$ contributes $L^{-2-p}$.

Set $x=L^{-2}$. A bulk cosmological term, internal curvature, two-form flux, and a Casimir density scaling as $L^{-6}$ contribute $x,x^2,x^3,x^4$, respectively. This is the usual competition between curvature and flux in a size potential. A flat torus has zero internal curvature and requires a separate source for $-b x^2$. [Navarro and Santiago, 2004](https://doi.org/10.1088/1475-7516/2004/09/005)

### The positive local minimum criterion

Let $V_m(x)=ax-bx^2+cx^m$ for $a,b,c>0$ and $m=3$ or $4$. At a stationary point $a=2bx-mcx^{m-1}$, giving

$$
V_m=x^2[b-(m-1)cx^{m-2}],\qquad
V_m''=-2b+m(m-1)cx^{m-2}.
$$

If $V_m''=0$ there, the third derivative is positive and the point is an inflection. Since $dx/dL\ne0$, the Hessian sign at stationarity agrees in either variable. A strict positive minimum thus exists at a stationary point exactly when

$$
\frac{2b}{m(m-1)c}<x^{m-2}<\frac{b}{(m-1)c}.
$$

On this interval $a(x)$ decreases strictly because $da/dx=-V_m''$. Its endpoint values give equivalent parameter tests.

| Potential | Stationary-point window | Parameter window |
|---|---|---|
| Cubic, $m=3$ | $b/(3c)<L^{-2}<b/(2c)$ | $b^2/4<ac<b^2/3$ |
| Quartic, $m=4$ | $b/(6c)<L^{-4}<b/(3c)$ | $4b^3/(27c)<a^2<8b^3/(27c)$ |

For the cubic, $b^2-3ac=0$ is the repeated-root condition for $V_3'$, and $b^2-4ac=0$ is that for $V_3/x$. For the quartic the corresponding normalized cubics are $t^3-t/2+A/4$ and $t^3-t+A$, with $t=x\sqrt{c/b}$ and $A=a\sqrt c/b^{3/2}$. Their discriminants give the stated endpoints.

There is a local maximum at smaller $x$, since $V'(0)=a>0$ and the derivative falls below zero before the minimum. The positive minimum lies above the limit $V(0)=0$. This makes it metastable in the size direction. It describes de Sitter in a four-dimensional Einstein model with positive Planck mass and the other fields held fixed.

### The two barrier heights

For the cubic the stationary points are $x_\pm=(b\pm\sqrt{b^2-3ac})/(3c)$. Integrating $V_3'=3c(x-x_-)(x-x_+)$ gives

$$
V_3(x_-)-V_3(x_+)=\frac{c}{2}(x_+-x_-)^3
=\frac{4(b^2-3ac)^{3/2}}{27c^2}.
$$

At the midpoint $x_+=5b/(12c)$ of the cubic stationary-point window, $ac/b^2=5/16$. The other stationary point is $x_-=b/(4c)$ and the barrier is $b^3/(432c^2)$. At $ac/b^2=1/3$ the points coalesce and the barrier vanishes.

For the quartic normalize by $V_4=(b^2/c)(At-t^2+t^4)$. The midpoint in $L^{-4}$ is $L^{-4}=b/(4c)$, hence $t_{\min}=1/2$, $A=1/2$, and $a^2=b^3/(4c)$. The stationary polynomial factors as

$$
4t^3-2t+\tfrac12=(t-\tfrac12)(4t^2+2t-1).
$$

The smaller positive root is $t_{\max}=(\sqrt5-1)/4$. Its curvature is negative and that of $1/2$ is positive. Using $4t_{\max}^2=1-2t_{\max}$ reduces the normalised peak height to $5t_{\max}/8-1/8$. The normalised minimum is $1/16$. Therefore

$$
\Delta V_{\rm mid}=\frac{5\sqrt5-11}{32}\frac{b^2}{c}>0.
$$

The sign follows from $125>121$. The normalised difference is the positive root of $256D^2+176D-1=0$. The midpoint in $a^2$ has $a^2=2b^3/(9c)$. Inside the window the derivative of the barrier in $A$ is $t_{\max}-t_{\min}<0$, so this quartic height occurs at a unique parameter.

### Casimir sign and the shape kinetic term

If an attractive term $-c_{\rm Cas}L^{-8}$, $c_{\rm Cas}>0$, leads as $L\to0^+$, it drives $V\to-\infty$. This conflicts with the $+\infty$ limit from the positive largest power in either truncated model above. In the quartic truncation with $c=-c_{\rm Cas}$, $V''=-2b-12c_{\rm Cas}x^2<0$ rules out a local minimum.

A mixed flux and Casimir potential can have a different local structure. Its large-$x$ limit still has the sign of the highest nonzero power. A positive limit in that regime requires another contribution that changes the leading coefficient or power.

For the shape coordinate $\chi$, the internal metric is $L^2\begin{pmatrix}1&\chi\\\chi&1\end{pmatrix}$. Its determinant gives $F=\sqrt{1-\chi^2}$ and its shape kinetic coefficient is $K_J=1/(2F)$. The Einstein-frame factor is $\tilde K=K_J/F+(3/2)(F'/F)^2$. In the normalization with kinetic action $-(M_{\rm Pl}^2/2)\tilde K(\partial\chi)^2$,

$$
\tilde K_\chi=\frac{1+2\chi^2}{2(1-\chi^2)^2},\qquad
\tilde K_\chi-\tfrac12=\frac{\chi^2(4-\chi^2)}{2(1-\chi^2)^2}\ge0
\quad (|\chi|<1).
$$

Equality holds at $\chi=0$. This excludes a wrong-sign kinetic term in the shape direction considered. Full compactification stability also requires the potential Hessian and kinetic matrix in all unfixed directions.

## 3. Finite fields, frames, and the icosahedral cone

### Two factorizations

The integer 181 is prime by trial division through 13. It is an illustrative choice: 21 is a nonresidue there and both polynomials below split. Over its field,

$$
\begin{aligned}
x^2-x-1&=(x-14)(x-168),\\
\Phi_{12}(x)=x^4-x^2+1&=(x-7)(x-26)(x-155)(x-174).
\end{aligned}
$$

The primary verifier multiplies the factors. The independent oracle checks distinct roots of the monic polynomials and compares degrees. The same field has no square root of 21, which obstructs reduction of the SIC generators to this field at a degree-one place.

### Welch bound and the dimension-six measurement

For $N$ unit vectors in dimension $d$, the frame operator has trace $N$ and rank at most $d$. Cauchy–Schwarz gives trace of its square at least $N^2/d$. Removing the $N$ diagonal unit overlaps and dividing by $N(N-1)$ gives the Welch bound $(N-d)/(d(N-1))$ on the largest squared overlap. At $N=d^2$, it gives $1/7$ for $d=6$ and $1/13$ for $d=12$. [Welch, 1974](https://doi.org/10.1109/TIT.1974.1055219)

Zauner's 1999 thesis proposed a Weyl–Heisenberg construction of symmetric informationally complete positive operator valued measures (SIC-POVMs). Grassl gave an exact dimension-six construction. [Zauner, 1999; 2011 English translation](https://doi.org/10.1142/S0219749911006776) · [Grassl, 2004](https://arxiv.org/abs/quant-ph/0406175)

The coefficient data here are the unnormalised $6a$ fiducial from the tabulation of Appleby, Yadsan-Appleby and Zauner. The $6a$ label follows the computer study of Scott and Grassl. [Fiducial tabulation](https://arxiv.org/abs/1209.1813) · [Scott and Grassl, 2010](https://arxiv.org/abs/0910.5784)

The primary verifier uses powers of $a=\sqrt{21}$, $r=\sqrt3$, $B=i\sqrt{6+2a}$, $t$, and $i$. Select $t$ as the root of $t^3-6t-2=0$ in $(13/5,1301/500)$, which is unique by monotonicity there. Conjugation flips $B,i$ and fixes the remaining generators. Rational bounds on the first coordinate at this embedding certify a positive norm.

The oracle uses $z=e^{i\pi/6}$ with $z^4-z^2+1=0$, replacing $r$ by $2z-z^3$ and $i$ by $z^3$. Both engines reduce products in finite polynomial quotients using these relations. Vanishing coefficient identities in these quotients hold under evaluation at the specified embedding.

For $j\in\mathbb Z/6\mathbb Z$, define $X|j\rangle=|j+1\rangle$ and $Z|j\rangle=z^{2j}|j\rangle$. The unnormalised orbit is $Z^qX^pv$. Conventional Weyl displacement phases have modulus one and cancel from the squared overlap.

Let $n=\langle v,v\rangle>0$. The primary verifier checks $7|\langle v,Z^qX^p v\rangle|^2=n^2$ for every nonidentity displacement. The commutation of $X$ and $Z$ up to phase then gives all ordered pairs. The oracle constructs the 36 matrices as sparse tables and checks each of the $36\cdot35=1260$ off-diagonal squared moduli after normalisation.

The 36 states are distinct as rays and attain the Welch bound. Their frame operator is $6I$ by equality in the trace inequality. Dividing each rank-one projector by six gives positive measurement operators summing to $I$.

The Gram matrix of the projectors, $G_{ij}=\operatorname{Tr}(P_iP_j)$, is $1/36$ on the diagonal and $1/252$ off it, with eigenvalues $1/42$ of multiplicity 35 and $1/6$. It is nonsingular, so the 36 projectors are linearly independent and span the 36-dimensional operator space. The measurement is informationally complete.

The maximum number of mutually unbiased bases in dimension six is a separate question. An upper bound of three has been reported using computer-assisted topological certification. This study leaves that external proof unverified. [Cárdenes Wuttig and Tindall, 2026](https://arxiv.org/abs/2611.06917)

### The icosahedral cone

Let $I_{12}$ be the icosahedron graph and $G_{13}$ its cone, formed by adding a hub joined to every shell vertex. The primary constructs the shell from cyclic permutations of $(0,\pm1,\pm\varphi)$ with $\varphi=(1+\sqrt5)/2$ and edges at squared distance $4$. The oracle uses two offset pentagons and two poles.

There are 30 shell edges and 12 spokes. For a simple graph the $i$-th diagonal entry of $A^2$ is $d_i=\sum_j A_{ij}A_{ji}$. Thus $\operatorname{Tr}(A^2)=\sum_i d_i=2|E|=84$. The graph has 13 vertices, shell degrees six and hub degree twelve.

Every cut has one nonempty side avoiding the hub, so there are $2^{12}-1=4095$ such sides. If a side has size $k$ and shell boundary $B$, the weighted cut is $sB+hk$ for shell weight $s$ and hub weight $h$. Both engines enumerate the minimum $B$ at each $k$. This gives unit edge connectivity 6 and connectivity 28 at $(s,h)=(5,3)$.

The cost there is $30s+12h=186$. A better or tied choice of nonnegative integer weights must satisfy $30s+12h\le186$, a finite range. Requiring all cut values to be at least 26, an illustrative threshold below the achieved 28, gives the unique least-cost choice $(5,3)$.

## 4. Heat release, entropy generation, and work

### Single-temperature ledger and reversible erasure

Fix a bath temperature $T>0$ and take $\dot Q_{\rm bnd}$ positive into the system. For heat exchanged at that bath temperature, the entropy balance is $\dot S_{\rm state}=\dot Q_{\rm bnd}/T+\dot S_{\rm gen}$ with $\dot S_{\rm gen}\ge0$. Define $\Pi_{\rm gen}=T\dot S_{\rm gen}$. Then

$$
-\dot Q_{\rm bnd}=\Pi_{\rm gen}-T\dot S_{\rm state}.
$$

In the reversible limit of erasing independent equiprobable bits, $\dot S_{\rm state}=-\dot N_{\rm erase}k_B\ln2$ and $\dot S_{\rm gen}=0$. The released heat is $\dot N_{\rm erase}k_BT\ln2$ at positive erasure rate in the ideal ledger. In units of this positive quantity the ledger reads $\Pi_{\rm gen}=0$, $T\dot S_{\rm state}=-1$, and $-\dot Q_{\rm bnd}=1$.

This is an exact counterexample to putting the Landauer floor on $\sum T\dot S_{\rm gen}$. The floor concerns heat delivered to the bath for isothermal erasure of an equiprobable bit, with the decrease in the memory's state entropy included. [Landauer, 1961](https://doi.org/10.1147/rd.53.0183)

### Cyclic heat and work balance with electromagnetic input

Let a cyclic device absorb heat $\dot Q_H$ at $T_H$, reject heat $\dot Q_C$ at $T_C$, and receive electromagnetic work $P_{\rm EM}$ carrying no entropy. Write $\dot W_{\rm out}$ for work delivered. The balances give

$$
\dot Q_C=T_C(\dot Q_H/T_H+\dot S_{\rm gen}),\qquad
\dot W_{\rm out}=\dot Q_H+P_{\rm EM}-\dot Q_C.
$$

Assume $0<T_C\le T_H$, $\dot Q_H,P_{\rm EM},\dot S_{\rm gen}\ge0$, and $D=\dot Q_H+P_{\rm EM}>0$. With $\eta_{\rm C}=1-T_C/T_H$ and $\xi=P_{\rm EM}/D$, the total-input ratio is

$$
\eta_{\rm pump}=\frac{\dot W_{\rm out}}D
=\eta_{\rm C}+(1-\eta_{\rm C})\xi-\frac{T_C\dot S_{\rm gen}}D,
\qquad
1-\eta_{\rm pump}=(1-\eta_{\rm C})(1-\xi)+\frac{T_C\dot S_{\rm gen}}D\ge0.
$$

Equality requires $\dot Q_H=0$ and $\dot S_{\rm gen}=0$. Nonnegative work output is a further operating condition for the ratio to lie in $[0,1]$. The net work after subtracting electromagnetic input is $\eta_{\rm C}\dot Q_H-T_C\dot S_{\rm gen}$.

Taking $(\dot Q_H,P_{\rm EM},T_C,T_H,\dot S_{\rm gen})=(-1,2,1,2,0)$ keeps $D>0$ and gives $\eta_{\rm pump}=3/2$. This algebraic example shows why the heat-input sign is needed.

## 5. Verification scope

The certificate stores exact values in canonical UTF-8 JSON. Rational quantities are reduced integer pairs. Neither engine loads the other's code, and the two derivations share no functions.

Both engines trust the same interpreter, `Fraction`, and `json` modules. The fault suite edits the same mathematical quantity in each engine, runs the corresponding probe in pure mathematics mode, and expects a named mathematical rejection.

Model inputs shared by both engines, not derived inside the bundle: the exponential metric ansatz, the published fiducial vector, the internal metric and the Weyl coefficient of the shape kinetic term, the normalization $b=c=1$ of the size potential, and the illustrative choices of the prime 181 and the cut threshold 26.

Claims supported by prose alone: the throat at $r=M$, the phantom scalar source, the convergence radius $1/(2e)$, and the uniqueness of the quartic barrier parameter. The Carnot deficit identity is compared coefficient by coefficient as an exact polynomial identity in the flows and temperatures, not at sample points.

Certificate edits must reach the certificate check. Injected runtime exceptions carry markers from inside the mathematics or certificate probe. A crash earns zero rejection credit.

A live control applies the scoring rule with the false assumption that every nonzero exit counts as a rejection and requires that version to fail. A separate live control spawns a child suite whose victim process raises a SIGTERM-ignoring grandchild sleeper, requires exit 13 from the nested suite, and confirms both descendant PIDs are dead afterward.
