# Certificate derivations

Write $K=\beta J$, $H=\beta h$, $x=e^K>1$ and $y=e^H>0$.
For a graph with $V$ sites and $E$ bonds, let $S=\sum_{ij}\sigma_i\sigma_j$
and $\mathcal M=\sum_i\sigma_i$. The weight is $x^S y^{\mathcal M}$. Parallel bonds have
separate labels. The verifier uses the weights directly.

## Chains and the finite-temperature obstruction

The bond weight $x^{ab}y^{(a+b)/2}$ gives

$$
T=\begin{pmatrix}xy & x^{-1} \\ x^{-1} & x/y\end{pmatrix}.
$$

In a closed walk every spin occurs in two field halves, so the sum is
$\mathrm{tr}(T^N)$. The code compares **every** coefficient of $x^S y^{\mathcal M}$
against a bit-string count before evaluating any weights.

At $y=1$, the vectors $(1,\pm1)$ have eigenvalues
$\lambda_\pm=x\pm x^{-1}$. Thus $\cosh K=\lambda_+/2$,
$\sinh K=\lambda_-/2$ and $v=\tanh K=\lambda_-/\lambda_+$.
The spin insertion $D=\mathrm{diag}(1,-1)$ exchanges the eigenvectors.
Taking the trace of $DT^rDT^{N-r}$, or summing the entries of
$DT^rDT^{N-1-r}$ on a path, gives

$$
Z_{\rm ring}=\lambda_+^N+\lambda_-^N,\qquad
C_{\rm ring}(r)=\frac{\lambda_+^{N-r}\lambda_-^r+
\lambda_-^{N-r}\lambda_+^r}{Z_{\rm ring}},
\qquad Z_{\rm open}=2\lambda_+^{N-1},\quad C_{\rm open}(r)=v^r.
$$

The code also compares the coefficients of each unnormalized correlation
numerator to a separate signed sum over configurations. It covers $0\le r<N$.

For $t=x-1>0$, $2x\lambda_-=4t+2t^2$ and
$2x(\lambda_+-\lambda_-)=4$. Thus $0<v<1$ at every finite $x>1$.
The correlation length has $0<-\log v=\xi^{-1}<\infty$.

To take the field limit **after** the volume limit, set
$A=x^2(y^2+1)$, $B=2y$, $F=x^2(y^2-1)$ and $R^2=F^2+B^2$.
The eigenvalues of $2xyT$ are $A\pm R$ with $R>0$ and
$A^2-R^2=4y^2(x^4-1)>0$. The smaller eigenvalue contributes a ratio
decaying geometrically in $N$. The limiting pressure per site is the analytic
function $\log((A+R)/(2xy))$. With $\delta=y\partial_y$, the code checks
$\delta A=A+F$ and $\delta R^2=2(R^2+AF)$ coefficientwise. Differentiation
gives $m=F/R$. As $y\to1$ from either side, $F\to0$ and $R\to2$.
Hence spontaneous magnetization vanishes for every finite $x>1$.

## Strips and domain walls

For a column $a$, let $V(a)$ be its internal bond sum. Use the formal variable
$q$ with $q^2=x$. The transfer entry and open end vector are

$$
T_{ab}=q^{V(a)+V(b)+2a\cdot b},\qquad u_a=q^{V(a)}.
$$

The trace of $T^M$ closes $M$ columns. The open contraction
$u^\top T^{M-1}u$ supplies the missing boundary halves. Only even powers
of $q$ may remain. The column calculation constructs its own interactions.

In the spin sum, each bond contributes $\cosh K(1+v\sigma_i\sigma_j)$.
Summing at a vertex kills every term with odd incident degree. For $h_k$
even subgraphs with $k$ edges and $H(v)=\sum_k h_k v^k$, this gives

$$
Z=2^V(\cosh K)^E H(v)
=2^{V-E}\sum_k h_k(x-x^{-1})^k(x+x^{-1})^{E-k}.
$$

Each non-tree edge closes a fundamental cycle. Its own bit occurs in no
other generator. These $E-V+1$ independent cycles span the even subgraphs
because a tree admits no nonempty even subgraph. The verifier checks
incidence, visits every combination by Gray code and checks exact division
in the expansion above.

On a planar rectangle pin the exterior face to $+1$. Assign spins to the
bounded faces. The dual edges with unequal endpoints cross exactly the
primal wall set. Each wall reduces the weight by $u=e^{-2K^*}$, so
$Z^*_{\rm fixed}/(x^*)^E=H(u)$. The verifier compares edge masks as sets.

On a torus a periodic dual spin assignment yields only the zero-winding
sector. Allow antiperiodic seams along either dual direction and pin one
dual spin to remove the twofold global reversal. Write $H_{ij}$ for the
four polynomials, indexed by horizontal and vertical winding modulo two.
The wall and cycle enumerators agree sector by sector, giving

$$
H(v)=\sum_{i,j=0}^1 H_{ij}(v)
=\frac{\sum_{i,j=0}^1 Z^*_{ij}(K^*)}{2(x^*)^E},\qquad u=v.
$$

For example, the $2\times2$ torus has $H_{00}=1+6v^4+v^8$ and
$H=1+4v^2+22v^4+4v^6+v^8$. The finite boundary-sector dependence also
appears in [Bugrij and Shadura](https://arxiv.org/abs/hep-th/9703037).

## Dual parameters and critical point

Write $p=1-v$, $q=1+v$. The map $v^*=p/q$ exchanges
$v$ and $e^{-2K}$ and is an involution. Using $\sinh(2K)=2v/(1-v^2)$,
the product identity clears to $4vpq=(1-v^2)(q^2-p^2)$.
The two cleared identities have degrees at most four, so equality at five
distinct rational nodes is sufficient. All denominators are positive for
$0<v<1$.

The fixed-point equation is $v^2+2v-1=0$. In the positive real embedding
of $\mathbb Q(\sqrt2)$ only $v_c=\sqrt2-1$ lies in $(0,1)$.
The code verifies $e^{2K_c}=1+\sqrt2$ and $\sinh(2K_c)=1$ in this field.
At this value the dual torus has the same grid, $E=2V$ and
$(x/\cosh K)^2=(1+v_c)^2=2$. Equating its untwisted partition function
to the primal one gives the additional check $H(v_c)=2H_{00}(v_c)$.

Identifying this self-dual value with the infinite square lattice critical
point uses [Beffara and Duminil-Copin, Theorem 1](https://www.unige.ch/~duminil/publi/2012smirnovfermionic.pdf).
The finite certificates establish the algebraic fixed point and the finite
partition identities. They do not establish a thermodynamic singularity.

## Lee–Yang zeros for every real x greater than one

Set $t=x^2-1>0$ and $z=y^{-2}$. A configuration with $k$ negative spins
and $a$ agreeing bonds contributes $(1+t)^a z^k$ to
$P(z)=x^E y^{-V}Z$. Global reversal implies $P(z)=z^V P(1/z)$.
For odd $V$, divide out $1+z$ exactly. For $m=\lfloor V/2\rfloor$, write

$$
P(z)=(1+z)^{V\bmod 2} z^m Q(w),\qquad w=(z+z^{-1})/2 .
$$

The recurrence $C_0=2$, $C_1=2w$, $C_{k+1}=2wC_k-C_{k-1}$ gives
$C_k=z^k+z^{-k}$. A binomial expansion in the reverse direction checks
every coefficient of $2^m P$.

Start the Sturm chain with $Q,Q'$ in $w$, omitting the derivative for
a constant. For consecutive rows $A,B$ the next row is
$-\mathrm{lc}(B)^2\mathrm{rem}(A,B)/s$. Here $s$ is initially one
and then the previous step's squared leading coefficient. All divisions in
$\mathbb Z[t]$ must be exact. These positive scales preserve Sturm signs.

For each degree $d=m,m-1,\ldots,0$, the verifier requires the leading
coefficient, $(-1)^d Q_d(-1)$ and $Q_d(1)$ to be nonzero polynomials
in $t$ with nonnegative coefficients. All three are strictly positive
throughout $t>0$. The endpoint variations are therefore $m$ and zero.
The final constant excludes repeated roots. Each of the $m$ distinct
interior roots lifts to two conjugate roots of $z^2-2wz+1$ of modulus one.
The odd case contributes one more root at $-1$. This accounts for the
entire degree on each graph.
