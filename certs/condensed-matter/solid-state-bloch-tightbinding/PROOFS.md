# Certificate derivations

## Bloch blocks

Use plane waves $e^{ikm}$ and take $H_{BA}=f$. With $\Gamma=\operatorname{diag}(1,-1)$,

$$
H(k)=\begin{pmatrix}0&\overline f\\ f&0\end{pmatrix},
\qquad H^2=|f|^2 I,\qquad \Gamma H+H\Gamma=0.
$$

For $f\ne0$, the columns $(\bar f,\pm |f|)^\top$ give energies $\pm|f|$. At $f=0$ the whole block vanishes. The certificates store the squares, so no square root is rounded.

| Lattice | $f$ | Convention |
|---|---|---|
| SSH | $v+w e^{ik}$ | $B_m$ couples to $A_m,A_{m+1}$ |
| Square | $2h(\cos x+\cos y)$ | Four axial neighbours on the opposite sublattice |
| Honeycomb | $h(1+e^{ix}+e^{iy})$ | The two angles are phases along the primitive translations |

The square stencil uses two orbitals. With odd periods it gives the bipartite double cover of the square torus. The honeycomb square expands to $h^2[3+2(\cos x+\cos y+\cos(x-y))]$.

The rational chart $(c,s)=((1-t^2)/(1+t^2),2t/(1+t^2))$ has $c^2+s^2=1$. Add $(-1,0)$ separately. For positive $v,w$,

$$
E^2=v^2+w^2+2vw c,\qquad
4E^2-4(v-w)^2=8vw(1+c)\ge0.
$$

Equality occurs at the zone boundary. The full gap closes precisely at $v=w$.

## Winding and orientation

The rational vertices follow the circle counterclockwise, including both real intercepts and both vertical extrema. Consecutive radii have positive determinant. For each oriented polygon edge $p\to q$, the signed test for the origin to be strictly to its left is $\det(p,q)>0$.

If $w>v$, the real intercepts straddle zero and their open segment lies inside the convex polygon. Each circular arc can deform to its chord without crossing zero because the intervening circular segment lies outside the polygon's interior. Both curves have winding $+1$. If $v>w$, the whole disk lies in the right half-plane and the winding is zero. At equality a vertex is zero and the winding is undefined. The verifier also counts signed crossings of the positive real ray with half-open endpoint rules.

## Finite Bloch–Wannier transform

For a primitive $N$th root $z$ set $F_{mj}=z^{mj}$. The geometric sum gives $F^\ast F=NI$. Thus $F/\sqrt N$ is unitary and $\sum_m|u_m|^2=N^{-1}\sum_j|(F^\ast u)_j|^2$. Applying the periodic hopping matrix to each column on each sublattice gives the corresponding block above with $e^{ik}=z^j$.

`bulk_verify.py` clears the hopping denominators and reduces every entry of the Gram and intertwining identities modulo $\Phi_N$. This keeps even the irrational Fourier modes exact. For the native torus `native_verify.py` reduces in two variables modulo $1+X+\dots+X^4$ and $1+Y+Y^2$. The 15 characters are closed under taking differences, so their sums check every Gram entry. It also transforms the actual output and compares it with the Bloch block acting on the transformed input.

For $N\ge3$, each periodic row of $H^2$ has diagonal $v^2+w^2$ and two neighbours of weight $vw$. Summing the diagonal and the squared row norms gives

$$
\operatorname{tr}H^2=2N(v^2+w^2),\qquad
\operatorname{tr}H^4=2N(v^4+4v^2w^2+w^4).
$$

The verifier evaluates both traces again by summing the Bloch energies to the corresponding powers.

## Cutting the chain

Write $Q=H_{BA}$ with diagonal $v_m$ and superdiagonal $w_m$. Grouping sublattices gives $\det H=(-1)^N(\det Q)^2$. In an open chain $Q$ is triangular. Adding the periodic corner $w_N$ introduces just one more permutation, the full cycle. Hence

$$
\det H_{\rm open}=(-1)^N\left(\prod_m v_m\right)^2,\qquad
\det H_{\rm ring}=(-1)^N\left(\prod_m v_m-(-1)^N\prod_m w_m\right)^2.
$$

For either boundary, $\Gamma$ is an involution and $\Gamma H\Gamma=-H$. It maps the $E$ eigenspace bijectively to the $-E$ eigenspace. Conjugating any odd power reverses its sign, so cyclicity forces its trace to vanish. The open verifier also multiplies the matrices through powers 1, 3, 5 and 7.

### Trivial obstruction

Set $r=v/w$. On a left half-line the zero-energy equations force $B=0$ and $A_m=(-r)^{m-1}A_1$. The norm diverges for $r\ge1$, exponentially when $r>1$. For any energy the other sublattice satisfies

$$
vw(B_{m-1}+B_{m+1})=(E^2-v^2-w^2)B_m,\qquad B_0=0.
$$

The two characteristic roots are reciprocal. If one decays, its solution alone cannot satisfy $B_0=0$. Unit-modulus roots, including repeated roots, yield no nonzero square-summable solution. Thus $B=0$, forcing $A=0$ for $E\ne0$. Reflection handles the opposite termination.

For a finite chain, $Q=vI+wU$ with a truncated shift of norm at most one. The reverse triangle inequality gives $\|Qx\|\ge(v-w)\|x\|$ when $v>w$, and likewise for $Q^\top$. Consequently $H^2\succeq(v-w)^2I$. Each trivial record supplies all $2N$ positive pivots for an exact $LDL^\top$ reconstruction of the difference in interleaved order. The verifier also checks every Gershgorin lower endpoint.

### Topological splitting

For $0<r<1$, put $L_m=(-r)^{m-1}$ on A and $R_m=(-r)^{N-m}$ on B. On the half-line the norm squared is $1/(1-r^2)$. At finite $N$ the only nonzero action on either trial is at the far end, with value $c=v(-r)^{N-1}$. Define

$$
S=\sum_{j=0}^{N-1}r^{2j},\quad
T=\sum_{j=0}^{N-1}(j+1)r^{2j},\quad
a=|c|=wr^N.
$$

The normalised projected coupling is exactly $c/S$. To bound the actual positive energy nearest zero, use $E_{\min}=1/\|Q^{-1}\|_2$. Above and on the diagonal $(Q^{-1})_{ij}=(-w/v)^{j-i}/v$. Summing by diagonal gives $\|Q^{-1}\|_F^2=T/a^2$ and $|L^\top Q^{-1}R|=T/a$, using the occupied sublattice coordinates. The operator norm lies between this matrix element divided by $S$ and the Frobenius norm. Therefore

$$
\frac{a^2}{T}\ \le\ E_{\min}^2\ \le\ \left(\frac{aS}{T}\right)^2 .
$$

The verifier constructs the inverse and checks both endpoints independently by testing positive definiteness of $H^2-\lambda I$ with leading minors. At fixed $r<1$, $S\to(1-r^2)^{-1}$ and $T\to(1-r^2)^{-2}$. The level separation $2E_{\min}$ is asymptotic to $2w(1-r^2)r^N$. Short chains need not have an in-gap pair.

## Disorder and staggering

For site-dependent positive bonds, $A_{m+1}=-(v_m/w_m)A_m$. One period multiplies the amplitude by $P=\prod_m(-v_m/w_m)$. Repetition yields a half-line norm squared equal to the first period's norm squared divided by $1-P^2$ exactly when $\prod_m v_m<\prod_m w_m$. The zero energy persists under bond changes preserving this inequality. Without periodicity the general test is convergence of $\sum_{n\ge0}|\prod_{m=1}^n(v_m/w_m)|^2$. A single finite product cannot settle convergence.

Adding a staggered potential gives $H_s=H+\Delta_s\Gamma$. Then $\{\Gamma,H_s\}=2\Delta_s I$ and $H_s^2=H^2+\Delta_s^2 I$. The half-line eigenstates lie on opposite sublattices and shift to $+\Delta_s$ and $-\Delta_s$. The truncated trials retain their far-end residuals at these energies. Each finite chiral pair instead gives energies $\pm\sqrt{E^2+\Delta_s^2}$ by restricting to its two-dimensional invariant subspace.

For the binary32 tail test $\Delta_s=1$, $v=1/2$ and $w=1$. The exact Rayleigh quotient of $H_s^2$ on $L$ is $1+4^{-N}/S$. The rounded calculation squares the rounded residual magnitude, divides by the rounded norm squared and adds one, rounding after each operation. Half the least positive subnormal is $2^{-150}$, which rounds to zero under ties-to-even.

## Integer kernels

For $t=p/q$ the native fixtures use $a=q^2-p^2$, $b=2pq$, $d=p^2+q^2$, including $q=0$ for the zone boundary. The returned squared energy is scaled by $d^2$. Hopping integers can also represent a common unit, whose square scales the energy squared. Since $d<2^{27}$, the factors $vd+wa$ and $wb$ have magnitude at most $14d<2^{31}$. Their sum of squares is at most $(14d)^2<2^{62}$ by the circle identity.

The left edge is multiplied by $w^{11}$, giving integer entries $(-v)^j w^{11-j}$ for $0\le j<12$. The reflected trial uses the same scale. Each entry has magnitude at most $7^{11}<2^{31}$. A lattice neighbour sum is bounded by $4\cdot2^{28}$. All products and anticommutator sums fit signed 64 bits. These bounds allow widening multiplication on AVX2 and AVX-512F without a 64-bit vector multiply extension.

For background on the SSH and Rice–Mele conventions, see [A Short Course on Topological Insulators](https://arxiv.org/abs/1509.02295), chapters 1 and 4.
