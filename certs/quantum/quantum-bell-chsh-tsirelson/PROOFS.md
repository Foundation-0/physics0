# What the certificates prove

## Local vertices and Fine’s theorem

For a fixed assignment of four signs,

$$
S=a_0(b_0+b_1)+a_1(b_0-b_1).
$$

Exactly one bracket vanishes. The other is $2$ or $-2$. Reversing both Alice signs reverses the score, giving eight assignments of each sign. A local behaviour is a convex mixture of these sixteen assignments, so every oriented CHSH inequality $\sigma\cdot E\le 2$ holds for $\prod_i\sigma_i=-1$.

The converse needs normalised, non-negative probabilities and consistent one-party marginals. [The construction](proof/local.py) checks them before looking at CHSH. It allows biased marginals.

Fix a setting $y$ and one value $b$ of $B_y$. Write $m=P(B_y=b)$, $p=P(A_0=+,B_y=b)$ and $q=P(A_1=+,B_y=b)$. The unknown mass $u=P(A_0=A_1=+,B_y=b)$ determines the whole slice, in the order $--,-+,+-,++$.

$$
(m-p-q+u,\ q-u,\ p-u,\ u)
$$

It is non-negative precisely for $\max(0,p+q-m)\le u\le \min(p,q)$. Summing the two intervals over $b$ gives an interval for $t=P(A_0=A_1=+)$. The two settings of Bob must allow the same $t$.

Expanding the endpoints gives eight lower and eight upper affine forms. Of their 64 pairwise differences (upper minus lower), 56 equal sums of two cell probabilities. The other eight equal $(2-\sigma\cdot E)/4$, once for each allowed sign pattern. In the `fine` array a pair gives the two zero-based cell indices in row order. A quadruple gives the sign pattern. Lower forms are the outer index.

Why is checking the identities at sixteen points sufficient? A normalised non-signalling table is determined by its four means and four correlators through

$$
4P(a,b\mid x,y)=1+a\langle A_x\rangle+b\langle B_y\rangle+abE_{xy}.
$$

The vertex coordinates augmented by a constant have rank nine. Evaluation at those vertices therefore determines every affine form on this entire space. The vertices saturating each of the 16 positivity and eight CHSH inequalities have augmented rank eight, as required for facets.

If there is no violation, choose the greatest lower bound for $t$. In each setting split $t$ across the two slices, filling the first as far as its upper bound and the second slice’s lower bound permit. The resulting triples $T_y(A_0,A_1,B_y)$ agree on $P(A_0,A_1)$ because the two means and $t$ determine this marginal. For each fixed Alice pair with mass $w>0$ put

$$
P(A_0,A_1,B_0,B_1)=T_0(A_0,A_1,B_0)\,T_1(A_0,A_1,B_1)/w.
$$

Give zero-mass pairs zero weight. Summing over either Bob variable recovers the other triple. This proves sufficiency for arbitrary probabilities. The quarter grid separately tests the algorithm by reconstructing each input from its returned weights or checking its separating inequality. For background see [Two Proofs of Fine’s Theorem](https://arxiv.org/abs/1403.7136).

## Tsirelson’s bound

Let $a,b$ be Alice’s two Hermitian reflections and $c,d$ Bob’s. Operators on opposite sides commute. The [word calculation](proof/quantum.py) preserves order within each side, cancels adjacent equal letters and represents $p+q\sqrt 2$ by two integers. For $C=ac+ad+bc-bd$ it gives

$$
C^2=4I-[a,b][c,d].
$$

With $U=abcd$ and $V=abdc$ it also gives

$$
8I-C^2=(I+U)^\dagger(I+U)+(I-V)^\dagger(I-V).
$$

Each term has non-negative expectation. Thus $\|C\|\le 2\sqrt 2$, and $S^2=\langle C\rangle^2\le\langle C^2\rangle\le 8$. Both linear inequalities are checked as well. For each sign $\epsilon=\pm1$,

$$
(\sqrt 2a-\epsilon(c+d))^2+(\sqrt 2b-\epsilon(c-d))^2
=2\sqrt 2(2\sqrt 2I-\epsilon C).
$$

### Rational directions and strict positivity

Start with $(u,v)=(2,1)$ and iterate $(u,v)\mapsto(2u+v,u)$. Write

$$
D=u^2+v^2,\qquad c_\theta=(u^2-v^2)/D,\qquad s_\theta=2uv/D.
$$

The update negates $u^2-2uv-v^2$, initially $-1$. Hence $(c_\theta-s_\theta)^2=1/D^2$, while $c_\theta^2+s_\theta^2=1$ and $D$ grows without bound.

Use the Werner state $\rho_r=r|\psi^-\rangle\langle\psi^-|+(1-r)I/4$, where $|\psi^-\rangle=(|01\rangle-|10\rangle)/\sqrt 2$. Measure $Z,X$ on Alice’s side and $-c_\theta Z-s_\theta X,-s_\theta Z+c_\theta X$ on Bob’s. Direct traces verify zero means and the cross block

$$
E=r\begin{pmatrix} c_\theta&s_\theta\\ s_\theta&-c_\theta\end{pmatrix},
\qquad P(a,b\mid x,y)=(1+abE_{xy})/4.
$$

Take either $r=1$ or $r=1-1/D^2$. Then $S=2r(c_\theta+s_\theta)>0$ and

$$
S^2=r^2(8-4/D^2),\qquad 0<8-S^2\le 20/D^2.
$$

Since $D\ge5$, both choices violate CHSH strictly. The bound on the gap proves arbitrary approach even for the strictly positive definite family.

For these unbiased experiments the identity row and column of the [first NPA moment matrix](https://arxiv.org/abs/quant-ph/0607119) split off as a scalar 1. The remaining Gram matrix, in order $A_0,A_1,B_0,B_1$, is

$$
G=\begin{pmatrix}I_2&E\\E^{\mathsf{T}}&I_2\end{pmatrix}.
$$

Its Schur complement is $(1-r^2)I_2$. The leading minors are $1,1,1-r^2,(1-r^2)^2$. At $r=1$ the rank is two. Below one all leading minors are positive. The verifier independently expands all 15 non-empty principal minors. For biased tables the four-observable block alone omits constraints on the means. A check of a supplied block does not decide general quantum feasibility.

### Why the PR box fails for every completion

The same unbiased probability rule with correlators $(1,1,1,-1)$ gives $S=4$. With zero same-party entries the full determinant is **positive** at 1. A third-order principal minor is $-1$, and $(\sqrt 2,0,-1,-1)$ is an eigenvector for $1-\sqrt 2$.

Allow an arbitrary real $t=G_{01}$. The principal triples containing both Alice settings and one Bob setting have determinants $-(1-t)^2$ and $-(1+t)^2$. Their sum is $-2(1+t^2)$, independent of the other free entry. The verifier identifies this polynomial at three distinct arguments since each determinant has degree at most two. A complex positive semidefinite completion would have a real part positive semidefinite on real vectors. This rules out complex completions too.

### Werner thresholds

At $r=1/3$ average the six product states with opposite eigenvalues on the same Pauli axis, two states for each of $X,Y,Z$. The resulting density matrix equals $\rho_{1/3}$. Mixing with $I/4$ covers every $0\le r\le 1/3$. Above this value the partial transpose has eigenvalue $(1-3r)/4$ on $|00\rangle+|11\rangle$. Each transposed product state is positive semidefinite, so this negative eigenvalue proves entanglement.

For non-constant binary qubit projective measurements, the observables are traceless. White noise therefore multiplies every singlet correlation by $r$. Using $\sqrt 2 B_0=-Z-X$ and $\sqrt 2 B_1=-Z+X$ gives $\sqrt 2 S=4r$ exactly, attaining the scaled upper bound. A constant observable makes a commutator vanish and cannot yield a violation. Thus CHSH violation is possible exactly when $r^2>1/2$. This threshold concerns the [two-setting CHSH experiment](https://arxiv.org/pdf/1707.09293#page=2).

## GHZ parity

Multiplying $XYY,YXY,YYX,XXX$ as preassigned signs uses each of the six signs twice. The product is $+1$. Negating the first three terms makes the product $-1$, so their signed sum $M=XXX-XYY-YXY-YYX$ must be $-2$ or $2$. Each occurs 32 times.

On $|000\rangle+|111\rangle$, every context swaps the two basis vectors. Each pair of $Y$ factors contributes $i^2$ or $(-i)^2$, both $-1$. Applying all four tensor products to the same state gives $(-1,-1,-1,+1)$, hence parity $-1$ and $M=4$. The omitted common normalisation is checked by the squared norm 2.

## A binary32 collision

Take $E=(t,t,t,-r)$ in setting order and zero same-party entries. Both tables use uniform marginals. The exact score and determinant are

$$
S=3t+r,\qquad \det G=(1-2t^2)(1-t^2-r^2)-(t^2-tr)^2.
$$

| $10^8t$ | $10^8r$ | $S^2-8$ | $\det G$ |
| ---: | ---: | ---: | ---: |
| 70710677 | 70710677 | negative | positive |
| 70710679 | 70710676 | positive | negative |

Both values of $t$ and both values of $r$ round to `3f3504f3` in hexadecimal. The [rounding verifier](proof/boundary.py) checks every word against both adjacent midpoints, with ties to even. For the common rounded value $q$, adding two pairs and squaring gives $8-2^{-21}$. The rounded product $q^2$ is $1/2-2^{-25}$. The two diagonal Schur entries therefore become $2^{-24}$ and the off-diagonal products cancel. The computed determinant is $2^{-48}$. The two exact inputs require opposite decisions even though the rounded computations are identical.
