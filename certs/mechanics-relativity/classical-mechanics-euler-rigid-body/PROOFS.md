# Proofs and certificate conventions

Let $J$ denote the identity matrix and $[v]$ the map $x\mapsto v\times x$.
The proofs use real vectors. The witnesses use integers and reduced fractions.
Positive square roots that occur in the orbit proof are checked through
equalities of their squares and explicit sign conditions.

## 1. Inertia about a specified origin

For masses $m_a>0$ at positions $r_a$ relative to the origin, put
$S=\sum_a m_a r_a r_a^\top$. The inertia tensor satisfies

$$
I=\sum_a m_a(\|r_a\|^2J-r_a r_a^\top)
  =\operatorname{tr}(S)J-S=\sum_a m_a[r_a]^\top[r_a].
$$

Thus $v^\top I v=\sum_a m_a\|r_a\times v\|^2\ge0$.
A nonzero $v$ lies in the kernel exactly when every position lies on the
line spanned by $v$. Hence $I$ is positive definite precisely when no
line **through the origin** contains all the masses. At the center of
mass this is equivalent to affine non-collinearity. For example, two
unit masses at $(\pm1,1,0)$ give a positive definite tensor at zero
and a singular tensor at their center.

### Principal moments and the perpendicular-axis theorem

Taking a trace gives $\operatorname{tr}(I)J-2I=2S\succeq0$.
On a unit principal direction $e_k$ the eigenvalue of this matrix is

$$
I_i+I_j-I_k=2\sum_a m_a(e_k\cdot r_a)^2\ge0,
\qquad \{i,j,k\}=\{1,2,3\}.
$$

All three inequalities follow without computing an eigenbasis. Equality
holds exactly when the masses lie in the plane through the origin normal
to $e_k$. For $e_3$ along the coordinate $z$ axis this says
$I_1+I_2=I_3$ exactly when all $z_a=0$. The coordinate identity
$I_{xx}+I_{yy}-I_{zz}=2\sum_a m_a z_a^2$ also holds in any frame.
The verifier checks all seven principal minors of each of $I$ and $2S$.
This covers rational tensors with irrational eigenvalues.

### Inverse construction and obstructions

Given any symmetric rational $I$, form $S=\operatorname{tr}(I)J/2-I$.
The condition $S\succeq0$ is also sufficient. For nonzero PSD $S$ choose
a positive diagonal pivot $p=S_{kk}$ and put $r=Se_k/p$.
Place mass $p/2$ at each of $r$ and $-r$. Their second moment is
$p rr^\top$. The remainder $S-p rr^\top$ has zero row and column $k$
and is PSD by completion of the square. Repeat at most three times.
If a nonzero remainder has no positive diagonal entry, it cannot be PSD.
An initial zero matrix needs just one positive mass at the origin.
All coordinates and masses are rational, the center is zero, and the
reconstructed tensor is $I$.

For diagonal $(1,1,3)$ the last gap is $-1$. For any nonnegative mass
measure with finite second moments this gap equals $2\int z^2\,dm\ge0$,
which rules out such a distribution. Testing only coordinate diagonals
can miss an obstruction. The tensor with all diagonal entries 2,
$I_{12}=I_{21}=3/2$ and other off-diagonal entries zero has three
coordinate gaps of 2. Its eigenvalue $7/2$ along $(1,1,0)$ gives a
principal gap of $6-7=-1$.

### Steiner translation

Set $M=\sum m_a$, $c=\sum m_a r_a/M$ and $s_a=r_a-c$.
For origin $c+d$ expand the second moment in $s_a-d$. The mixed terms
vanish since $\sum m_a s_a=0$. Consequently

$$
I^{(c+d)}=I^{(c)}+M(\|d\|^2J-dd^\top),\qquad
\operatorname{tr}I^{(c+d)}-\operatorname{tr}I^{(c)}=2M\|d\|^2.
$$

Since $M>0$, the trace has a unique minimum at $d=0$.

## 2. Euler flow and Poinsot geometry

Use a principal frame with $0<I_1\le I_2\le I_3$. Write $L=I\omega$,
$E=2T=L\cdot\omega$, $C=L\cdot L$ and $f=L\times\omega$.
The body equations are $\dot L=f$, or
$I_i\dot\omega_i=(I_j-I_k)\omega_j\omega_k$ for cyclic $(i,j,k)$.
Orthogonality of the cross product gives two polynomial identities

$$
\dot E=2\omega\cdot f=0,\qquad \dot C=2L\cdot f=0.
$$

The verifier also expands both dot products in six independent variables.
The trajectory in momentum space stays on the sphere $C=\|L\|^2$
and the ellipsoid $E=\sum_j L_j^2/I_j$. In velocity space,

$$
C-I_1E=\sum_j I_j(I_j-I_1)\omega_j^2,\qquad
I_3E-C=\sum_j I_j(I_3-I_j)\omega_j^2.
$$

Both sums are nonnegative. For $C>0$ this gives
$1/I_3\le E/C\le1/I_1$. Equality on either side requires support
in the corresponding extremal eigenspace. With distinct moments a pure
intermediate-axis spin gives the interior value $1/I_2$.

For nonzero $\omega$ the plane $L\cdot v=E$ supports the velocity
ellipsoid $v^\top I v=E$ at $\omega$. Indeed,

$$
E(v^\top I v)-(L\cdot v)^2
=\sum_{i<j} I_i I_j(\omega_i v_j-\omega_j v_i)^2\ge0.
$$

Scaling the ellipsoid to unit energy gives squared plane distance $E/C$.
The body-frame equation for $L$ cancels $\omega\times L$ when
differentiating in space, so the spatial normal is fixed.

## 3. The intermediate-axis theorem

Assume $I_1<I_2<I_3$ and consider the nonzero spin $\Omega e_k$ in
angular velocity. Stability here concerns the reduced body variables.

### Linearization

For velocity perturbation $u$, the derivative of the field for $\omega$
is $I^{-1}((Iu)\times\Omega e_k+I_k\Omega e_k\times u)$.
There is a zero axial mode. The transverse block has zero diagonal.
The product of its off-diagonal entries gives

$$
\begin{aligned}
\lambda_1^2&=-\Omega^2 (I_2-I_1)(I_3-I_1)/(I_2I_3)<0,\\
\lambda_2^2&= \ \Omega^2 (I_2-I_1)(I_3-I_2)/(I_1I_3)>0,\\
\lambda_3^2&=-\Omega^2 (I_3-I_1)(I_3-I_2)/(I_1I_2)<0.
\end{aligned}
$$

The first and third poles are transverse elliptic centers. The second is
a hyperbolic saddle on its momentum sphere. The next argument establishes
the nonlinear behavior directly.

### Energy–Casimir definiteness

Put $R=|I_k\Omega|$ and $\delta L=L-I_k\Omega e_k$. The exact increment
of $T-C/(2I_k)$ from the pole is

$$
Q_k=\tfrac12\sum_j (1/I_j-1/I_k)\delta L_j^2.
$$

Its transverse signs are $(-,-)$, $(+,-)$ and $(+,+)$ for axes 1,
2 and 3 respectively. For $k=1,3$ choose $\sigma=-1,+1$ respectively.
The conserved quantity

$$
V=\sigma\,2I_k Q_k+(C-R^2)^2/R^2
$$

is nonnegative and vanishes only at the two poles $\pm R e_k$.
A sufficiently small sphere about either pole excludes the other pole
and has a strictly positive minimum of $V$ by compactness. Nearby initial
states with smaller $V$ cannot cross that sphere. This proves Lyapunov
stability including axial perturbations.

### Nonlinear escape on the separatrix

For axis 2 define $a=1/I_1-1/I_2>0$ and $b=1/I_2-1/I_3>0$.
The zero set of $2I_2Q_2=I_2E-C$ is a pair of invariant planes

$$
a L_1^2=b L_3^2
\quad\Longleftrightarrow\quad
I_1(I_2-I_1)\omega_1^2=I_3(I_3-I_2)\omega_3^2.
$$

The planes meet on an axis of equilibria. Uniqueness of the flow prevents
a moving solution from switching planes there. To prove instability, set
$s=\operatorname{sign}(\Omega)$, $R=|I_2\Omega|$ and

$$
X=\sqrt{2b/(a+b)},\qquad Z=\sqrt{2a/(a+b)},\qquad
q(t)=q_0\exp(R\sqrt{ab}\,t),\quad q_0>0.
$$

Write $D=1+2q^2$, $u=(1-2q^2)/D$, $v=2q/D$.
Then $u^2+2v^2=1$, $q\,du/dq=-2v^2$ and $q\,dv/dq=uv$.
The curve

$$
L=R(Xv,\ s u,\ -s Zv)
$$

has $C=R^2$ and $Q_2=0$. It solves
$\dot L=(-bL_2L_3,(a+b)L_3L_1,-aL_1L_2)$ because
$bZ=\sqrt{ab}X$, $aX=\sqrt{ab}Z$ and $(a+b)XZ=2\sqrt{ab}$.
The verifier clears the denominators in the derivative identities and
checks the positive coefficients by their squares. For $(6,8,12)$,
$X=Z=1$, giving rational samples for both signs of the spin.

The limits at $q=0$ and $q\to\infty$ are opposite poles. The squared
distance to $s R e_2$ is $8R^2q^2/D$. Initial states with $q_0$ arbitrarily
close to zero reach $q=1$ in finite time and attain squared distance
$8R^2/3$. This supplies the escape argument for the Dzhanibekov instability.

## 4. Finite rotations and time stepping

### Cayley rotations

For $S=[v]$ and rational $v,t$, set $R(t)=(J-tS)^{-1}(J+tS)$.
The two factors commute, $S^\top=-S$ and
$\det(J\pm tS)=1+t^2\|v\|^2>0$. Thus $R^\top R=J$ and $\det R=1$.
With $t=1$ and generators $[e_1],[e_2]$ respectively one obtains

$$
R_x=\begin{pmatrix}1&0&0\\0&0&-1\\0&1&0\end{pmatrix},\qquad
R_y=\begin{pmatrix}0&0&1\\0&1&0\\-1&0&0\end{pmatrix}.
$$

Direct multiplication gives $\|R_xR_y-R_yR_x\|_F^2=6$.
Vector addition commutes, so it cannot faithfully encode composition of
these finite rotations. Infinitesimal generators add to first order.

### Rational Lie–Poisson splitting

Split $T=\sum_k L_k^2/(2I_k)$ and apply one step for each term in
order $1,2,3$. The $k$th subfield is $-(L_k/I_k)[e_k]L$. Use
$S=[e_k]$, $t=-hL_k/(2I_k)$ and update $L$ to $R(t)L$ using the
**current** component $L_k$. This leaves $L_k$ fixed, so it is the
implicit midpoint rule for that subfield. It is an exact rational
rotation by $2\arctan t$. The continuous subflow through time $h$
has angle $-hL_k/I_k$, generally different. Each step preserves $C$
and is inverted by negating $h$. Invert the composition in reverse order.

The dependence on $L_k$ matters for the Poisson property. Differentiating
the matrix equation gives $(J-tS)R'=S(J+R)$. For $F(L)=R(t)L$ the
Jacobian is $A=R-h(R'L)e_k^\top/(2I_k)$. Since
$R^\top R'=2S/(1+t^2)$ and $e_k^\top S=0$, the determinant lemma gives
$\det A=1$. Differentiating $\|F\|^2=\|L\|^2$ yields $A^\top F=L$.
The cross-product transformation rule now gives

$$
A[L]A^\top=(\det A)[A^{-\top}L]=[F].
$$

Thus the composition is Lie–Poisson. Each recorded step is checked for
this identity, determinant one, norm preservation and reversibility.

### Full implicit midpoint

Choose a rational midpoint $p$, let $g=p\times I^{-1}p$ and set
$L_-=p-hg/2$, $L_+=p+hg/2$. These endpoints satisfy the full midpoint
equation and $L_+=R(-h/2)L_-$ for generator $[I^{-1}p]$.
The changes in $C$ and $E$ are $2h\,p\cdot g$ and
$2h\,(I^{-1}p)\cdot g$, both zero. The witnesses certify exact solutions
for their recorded starts and steps.

### Explicit Euler

For $L_+=L+hf$ the two vanishing linear terms leave

$$
C_+-C=h^2\|f\|^2,\qquad E_+-E=h^2\sum_j f_j^2/I_j.
$$

Both changes are strictly positive if $h\ne0$ and $f\ne0$.
At an equilibrium both vanish. For an explicit divergent orbit use
$(I_1,I_2,I_3)=(1/4,1/3,1/2)$, $h=1$ and $L=(x,y,x)$.
Then $\omega=(4x,3y,2x)$ and the update reduces to

$$
x_+=(1-y)x,\qquad y_+=y+2x^2.
$$

Starting at $(x,y)=(1,3)$ gives $y\ge3$ and $|x_+|\ge2|x|$ at every
step. Both $C$ and $E$ grow without bound. The verifier checks the
recurrence as a polynomial identity and executes its first eight steps.
