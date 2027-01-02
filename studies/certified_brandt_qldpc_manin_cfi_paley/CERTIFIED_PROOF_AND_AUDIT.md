# Executive Verdict

**CERTIFIED_WITH_REPAIRS**

The five specified CSS codes, the analytic rank lower bounds, the two level-71 projections, all seven finite fixed-pin thresholds and the conference-lift spectra survive independent calculation. Two proposed universal statements fail. A central Brandt lift has distance **106** while the scalar kernel has distance **84**. A cubic disconnected CFI base has fixed-pin threshold **1** and treewidth-two deletion number **3**. The replacements and their hypotheses are given below.

| Pillar | Verdict | Certified result | Corrections and limits |
|---|---|---|---|
| 1. Brandt, CSS and girth | CERTIFIED_WITH_REPAIRS | Orders through 97, fields at 73 and 97, Sturm and joint inertia tests, all five exact distances, sharp three-clause girth test | The displayed 73a model is 73a2, 2-isogenous to 73a1. Primitive weights have four extra small primes. $B_{71}(71)=I$ although $W\ne I$. Overlap needs scalar cycle conditions. A genuine repeated edge needs group order at least 9. The scalar ceiling needs a surviving word. |
| 2. Manin and Gross | CERTIFIED | Analytic orders at least 10 at $(59,-2231)$ and 8 at $(47,-15199)$, and selective vanishing at $(71,-119)$ and $(71,-287)$ | The two maps swap the 71 labels. The polynomials here fix them. $+5$ splits at 59. “First” is ordered by absolute discriminant within the specified search. |
| 3. Zero-counting CFI | CERTIFIED_WITH_REPAIRS | All cliques, all requested fixed-pin examples, connected lower bound, equality with named fibers and for the uncolored classes proved below | Unrestricted equality is false. Uncolored equality for every connected base remains unproved here. Rebinding variables changes the answer. $K_{2,3}$ has feedback vertex number 1. The earlier two-pin orbit list for $K_6$ is incomplete. |
| 4. Robin precision and Paley/Paulus lifts | CERTIFIED | Symbolic identity for $N\ge2$, a consistent extension to 1, all Paley primes in scope, independent exhaustive classification and testing of 15 Paulus bases | Both boundary contributions coincide at 1. A scalar shift affects precision but leaves commutation unchanged. The lift has degree $p-1$. |

**Reading the verdict.** The certification applies to the statements in this report. Each infinite-family conclusion has a mathematical argument. The standalone program proves the finite premises by enumeration or exact algebra. It does not formalize the background theorems of arithmetic geometry in a proof assistant. No claim of publication priority, equality of analytic and algebraic rank, or universal superiority over the IBM construction is implicit. The BPT column uses the requested score $kd^2/n$. It is a comparison of parameters and supplies no geometric locality guarantee.

**Source control.** Five independent discovery maps supplied the audit targets. Only definitions and construction specifications were consulted in the target sources. No target verifier was run or imported. Shift lists, curve coefficients, discriminants and designated tests specify the instances. All class representatives, matrices, symbols, code checks, graphs and isomorphism searches are generated inside the new verifier. It reads no project data. Polynomial coefficient arrays in its output start with degree zero.

## Pillar 1. Definite orders, spectra and binary lifts

### Three matrices that must be distinguished

Let $B_p(\ell)$ act on column functions on left ideal classes, with constant row sum $\ell+1$ for prime $\ell\ne p$. Write $u_i$ for the order of the right unit group, $L=\operatorname{lcm}_i u_i$ and
$$
 W=\operatorname{diag}(L/u_i),\qquad U=B_p(p).
$$
The first is the primitive integral symmetrizer. The second is the ramified involution. On the cuspidal eigenspaces the Fricke operator $w_p$ is $-U$. In weight two the untwisted root number there is $-w_p=U$. Conjugation on modular symbols is a further, independent involution.

**Corrected weight theorem.** For prime level the following equivalences hold.
$$
 W=I\quad\Longleftrightarrow\quad
 p\in\{2,3,5,7\}\ \text{or}\ p\equiv1\pmod {12},
 \qquad
 (\forall i,\ u_i=2)\quad\Longleftrightarrow\quad p\equiv1\pmod {12}.
$$
For $p>3$, the Deuring correspondence identifies classes with supersingular $j$-invariants over the algebraic closure and right units with automorphisms. The only exceptional automorphism orders are 4 at 1728 and 6 at 0. Their occurrence indicators are $e_4=[p\equiv3\bmod4]$ and $e_6=[p\equiv2\bmod3]$. Indeed the Hasse criterion tests the coefficient of $x^{p-1}$ in $(x^3-x)^{(p-1)/2}$ or $(x^3+1)^{(p-1)/2}$. The required binomial term exists exactly when $4\mid p-1$ or $3\mid p-1$, respectively, and then is nonzero modulo $p$. The mass formula gives
$$
 \sum_i 1/u_i=(p-1)/24,\qquad
 h=(p-1)/12+e_4/2+2e_6/3.
$$
This mass uses full units. See [Voight, Quaternion Algebras, Theorem 25.1.1 and Chapters 41 and 42](https://jvoight.github.io/quat-book.pdf), accounting for the factor of two for units modulo signs. Above 3, a constant exceptional unit size requires one class, since each exceptional type occurs at most once. This leaves only 5 and 7. At 2 and 3 the explicit orders below have 24 and 12 units and alone exhaust the mass. At 13 the sole class has two units. This proves both equivalences. Using the unnormalized diagonal $u_i/2$ would give the second criterion.

Detailed balance is $WB=B^t W$. For any unramified prime $\ell$, symmetry of $B$ forces $W\mathbf 1$ to be a right eigenvector at $\ell+1$. That space is one-dimensional by the prime-level Brandt correspondence and the weight-two Ramanujan bound $2\sqrt\ell<\ell+1$. Hence $W=I$ by primitivity. The converse follows directly. The finite tests below also check the eigenvalue bounds independently of this general bound. Neither criterion characterizes $U=I$.

### Exact order and ideal algorithm

The verifier uses four integral coordinates divided by a common denominator $d$. With $i^2=-r,\ j^2=-s,\ k=ij=-ji$, reduced norm is $x_0^2+r x_1^2+s x_2^2+rs x_3^2$ in rational coordinates. It takes the following bases.

* At 2 use $r=s=1$, the Hurwitz basis $1,i,j,(1+i+j+k)/2$.
* At $p\equiv3\bmod4$ use $r=1,s=p$, with $1,i,(1+j)/2,(i+k)/2$.
* At $p\equiv1\bmod4$ put $s=p$, take the first prime $r\equiv3\bmod4$ for which $-p$ is a nonzero square modulo $r$, and choose the least nonnegative $a$ with $a^2\equiv-p\bmod r$. Use $1,(1+i)/2,(j+k)/2,(ai+k)/r$. Both 73 and 97 use $r=7$.

The algebra is definite. In the last case the local symbol at $r$ is $(-p/r)=1$ and at $p$ it is $(-r/p)=(p/r)=-1$ by reciprocity, where the parentheses here denote Legendre symbols. In the middle case $(-1/p)=-1$. Other odd finite places are split, so reciprocity settles 2. For the Hurwitz case only 2 and infinity ramify. In all three cases the code checks conjugate-product closure on a basis and the positive trace determinant $(4rs\,\operatorname{covol} O)^2=p^2$. Each lattice contains 1, so conjugate-product closure implies ring closure. The determinant proves maximality, since the reduced discriminant is already the algebra discriminant.

For each small prime $l\ne p$, take projective, norm-zero generators $\alpha$ in $O/lO$ and form $O\alpha+lO$. In the split matrix algebra a nonzero singular element has rank one and generates a minimal left ideal. The lifted ideals have index $l^2$, checked by determinants. There are $l+1$ possible minimal left ideals. It is safe to stop earlier once the positive mass is exhausted.

For left ideals $I,J$ of norms $s_I,s_J$, let $C_{IJ}=\overline I J$ denote the lattice spanned by all basis products. Local principality gives
$$
 \{x:Ix\subseteq J\}=C_{IJ}/s_I.
$$
Indeed locally $I=Oa,J=Ob$ give $a^{-1}Ob$. An element of $C_{IJ}$ of norm $s_I s_J$ gives equality of ideals after dividing by $s_I$, since the indices match. This tests equivalence without confusing classes whose right orders happen to be isomorphic. For $I=J$ the same count is $u_I$. For prime $\ell$ the matrix entry is
$$
 B_p(\ell)_{IJ}=
 \frac{\#\{z\in C_{IJ}:\operatorname{nrd}z=\ell s_I s_J\}}{u_J}.
$$
Right multiplication by $\overline z/s_J$ maps $J$ into $I$ with relative norm $\ell$. Its image is counted once per unit of the source. This proves the row convention and detailed balance. At $p$ there is a single local neighbor, with square homothetic to the starting ideal. The code checks the involution, all row sums, weighted column sums and pairwise commutation.

Triangularization uses integral Euclidean row operations, taking coordinates in order $k,j,i,1$. For a norm bound, each successive coordinate has a fixed offset and positive step. Its interval comes from the remaining diagonal quadratic budget by integer square root. For norm equality only the two possible scalar roots remain, with zero counted once. Completeness follows by induction on coordinates, including negative endpoints. The finitely searched primes suffice because the distinct classes meet the exact mass. The calculations run for **every prime through 97**. The following rows show the requested controls. Exponents in the units column are multiplicities.

| $p$ | $h$ | Units, sorted | $W=I$ | $U=I$ |
|---|---:|---|---|---|
| 2, 3, 5, 7 | 1 each | $24,12,6,4$ respectively | yes | yes |
| 11 | 2 | $4,6$ | no | yes |
| 13 | 1 | $2$ | yes | yes |
| 17, 19 | 2 each | $2,6$ and $2,4$ | no | yes |
| 23 | 3 | $2,4,6$ | no | yes |
| 29, 31 | 3 each | $2^2,6$ and $2^2,4$ | no | yes |
| 37 | 3 | $2^3$ | yes | no |
| 41 | 4 | $2^3,6$ | no | yes |
| 47 | 5 | $2^3,4,6$ | no | yes |
| 53 | 5 | $2^4,6$ | no | no |
| 59 | 6 | $2^4,4,6$ | no | yes |
| 61 | 5 | $2^5$ | yes | no |
| 67 | 6 | $2^5,4$ | no | no |
| 71 | 7 | $2^5,4,6$ | no | yes |
| 73 | 6 | $2^6$ | yes | no |
| 97 | 8 | $2^8$ | yes | no |

### Fields, operators and exact spectral tests

The representatives at 73 and 97 have norms $(1,2,3,3,3,3)$ and $(1,2,3,3,3,3,5,5)$, respectively. The masses are $3,4$. Newton identities applied to traces against $(I\pm U)/2$, with the constant line removed from the positive block, give the following factors for $B_p(2)$. Labels within this report refer to the polynomials. The Fricke signs are opposite the displayed $U$ signs.

| Level and orbit | $U$ | Polynomial | Field |
|---|---:|---|---|
| 73a | $+1$ | $x-1$ | $\mathbf Q$ |
| 73b | $+1$ | $x^2-x-3$ | $\mathbf Q(\sqrt{13})$ |
| 73c | $-1$ | $x^2+3x+1$ | $\mathbf Q(\sqrt5)$ |
| 97a | $-1$ | $x^3+4x^2+3x-1$ | cyclic cubic, discriminant 49 |
| 97b | $+1$ | $x^4-3x^3-x^2+6x-1$ | quartic, discriminant 2777, closure group $S_4$ |

The full cuspidal space is new since level one has no weight-two cusp forms. Each factor occurs once. All commuting rational Hecke actions on its primary space lie in the centralizer $\mathbf Q[B_p(2)]$ restricted to that space, a field since its dimension equals the irreducible degree. Hence these are the full coefficient fields.

**Curve-label repair.** The model $E:y^2+xy=x^3-x^2-x$ is **73a2** in [Cremona's table of integral models](https://raw.githubusercontent.com/JohnCremona/ecdata/master/allcurves/allcurves.00000-09999). The arithmetic factor is correctly represented by **73a1**, with equation $y^2+xy=x^3-x^2+4x-3$. One can derive the other model directly. Complete the square with $Y=y+x/2$, so $Y^2=x^3+ax^2+cx$ with $a=-3/4,c=-1$. Set
$$
 X=x+a+c/x,\qquad V=Y(1-c/x^2).
$$
Substitution gives $V^2=X^3-2aX^2+(a^2-4c)X$. This nonconstant map of smooth projective curves takes infinity to infinity. It has degree two since $X$ has poles of order two at infinity and at $(0,0)$ and the target coordinate has one double pole. Thus it is a 2-isogeny. Putting $X=x'+a,\ V=y'+x'/2$ gives the equation of 73a1 above. The verifier checks the polynomial identity after clearing denominators and derives the translated coefficients. The two discriminants in this order are $73$ and $-73^2$. In both cases $c_4$ is a unit at 73, giving multiplicative reduction there and good reduction elsewhere, hence conductor 73. Direct counts including infinity at $2,3,5,7,11$ give traces $(1,0,2,2,-2)$ for each curve on the computed line. Modularity and the unique $a_2=1$ line identify the isogeny factor. These primes also determine every coefficient through the modular Sturm bound $\lfloor74/6\rfloor=12$ by the Euler recurrence.

For the cubic $g$ at 97, $t^3g(t+t^{-1}-1)=1+t+\cdots+t^6$. This proves the real seventh cyclotomic identification. The polynomial is irreducible modulo 2, its discriminant is 49, and the field is cyclic. Index seven would give field discriminant 1, excluded by Minkowski's bound. For the quartic the discriminant is the prime 2777. At primes $3,2,23,29$ the cycle types are $(4),(1,3),(1,1,2),(2,2)$ respectively. Irreducibility and the first two types force group order divisible by 12, and a 4-cycle excludes $A_4$. These computations use the determinant of multiplication by the derivative, with sign $(-1)^{n(n-1)/2}$. At a prime $t$ away from the discriminant, the degree of $\gcd(f,X^{t^j}-X)$ is the sum of degrees of factors of degrees dividing $j$. Successive subtraction gives the cycle types by the Frobenius factorization theorem.

**Sturm and Bass.** For each $p$ in $37,41,47,53,59,61,67,71,73,97$ and $\ell$ in $2,3,5,7,11,13$, divide the characteristic polynomial by $x-(\ell+1)$, obtaining $f$ of degree $g=h-1$. The signed Euclidean Sturm sequence for $f/\gcd(f,f')$ counts roots between $\pm2\sqrt{\ell}$, then recursion on the gcd counts repetitions. Endpoint signs reduce to comparing the squares of opposite-sign terms in $a+b\sqrt\ell$, and endpoint roots fail the test. All $g$ roots lie strictly inside. The program expands
$$
 R(u)=u^g f(u^{-1}+\ell u)=\prod_{\lambda}(1-\lambda u+\ell u^2)
 \ \in\mathbf Z[u],\qquad R_{g+j}=\ell^j R_{g-j}.
$$
Every root has absolute value $\ell^{-1/2}$ by the quadratic formula. The omitted constant-line factor is $(1-u)(1-\ell u)$. At $\ell=2$ the coefficients from degree zero through the midpoint for 71, 73 and 97 are respectively $(1,1,3,5,11,13,27)$, $(1,1,3,3,5,7)$ and $(1,1,4,4,7,11,9,29)$. This is scaled reciprocity. Ordinary unscaled palindromicity already fails at the leading coefficient. The RH statement here concerns the nontrivial Bass determinant. Interpreting a weighted Brandt matrix, or a graph with fixed points under edge reversal, as an ordinary simple graph zeta function would require additional hypotheses.

**Joint Sylvester-Hankel argument.** Let $A=B_p(2)$ and $B=B_p(3)$. They are commuting self-adjoint operators in the $W$ metric. The verifier finds $C=A+jB$ with a full-rank trace Gram matrix on $1,C,\ldots,C^{h-1}$. For each of
$$
 D=I,\quad F=8I-A^2,\quad G=12I-B^2,\quad FG
$$
use $H_D(r,s)=\operatorname{tr}(DC^{r+s})$ for $0\le r,s<h$. In a joint eigenbasis this is a Vandermonde congruence of the diagonal of $D$. Full Gram rank verifies the separation assumption, and all localizing matrices are nonsingular. Exact symmetric elimination computes signatures, replacing a zero-diagonal pair by a sum vector when needed. For $\alpha,\beta=\pm1$ the quadrant multiplicities are
$$
 4c_{\alpha\beta}=h+\alpha\,\operatorname{sig}H_F+
 \beta\,\operatorname{sig}H_G+\alpha\beta\,\operatorname{sig}H_{FG}.
$$
In order $(++,-+,+-,--)$ the output is $(h-1,0,0,1)$ in all ten cases. The sole violation is $(3,4)$. Three controls with the same two marginal spectra give $(2,0,0,2),(0,2,2,0),(1,1,1,1)$. A mixed sign alone does not distinguish two inside coordinates from two outside. A rank-deficient Gram matrix cannot support this inversion for $h$ distinct points, and endpoint eigenvalues require extra zero categories.

**Additional field controls.** At 67, the $U=+1$ cuspidal polynomial is $(x-2)(x^2+x-1)$ and the $U=-1$ polynomial is $x^2+3x+1$. Thus two distinct primary spaces have field $\mathbf Q(\sqrt5)$. The cubic factors from $(53,2),(61,2),(41,3)$ are respectively $x^3+x^2-3x-1$, $z^3-z^2-3z+1$ and $y^3-4y+2$. Each is irreducible modulo 3. The code verifies $z=-x$, $y=x^2+x-2$, $x=y^2+y-3$ in the quotient rings. The discriminant is 148. Only 2 could divide the index, and translation $x\mapsto x+1$ gives a 2-Eisenstein polynomial, so the local power basis is maximal. This field is distinct from the discriminant-257 field at 71.

### Binary CSS audit and exact distances

Use $A=A_1$, $B=A_2$, $P=A^t$, $Q=B^t$ over $\mathbb F_2$. Set
$$
 H_X=[A\mid B],\qquad H_Z=[Q\mid P],\qquad
 \mathcal H_X=\ker H_Z/\operatorname{im} H_X^t .
$$
Commutation gives $H_X H_Z^t=AB+BA=0$. The paired space $\mathcal H_Z$ interchanges X and Z. Both have dimension $k=n-\operatorname{rank}H_X-\operatorname{rank}H_Z$. For each of the five codes in the comparison table, inversion of the finite abelian lift group conjugates both blocks to their transposes. Together with swapping the qubit halves it exchanges the two check spaces by an involutive permutation. Thus it preserves weight and interchanges the two logical spaces. The program checks the permutation row by row.

A tag $t$ connects row $(i,g)$ to column $(j,g+t)$. Products of tags denote addition of shifts. For square matrices, a scalar group element acts on every diagonal block. The following are the exact specifications used.

* Over $C_2\times C_3$, take $A=I+B_{73}(2)x+xyI$, $B=I+B_{73}(3)y+xyI$ with $x,y$ the respective generators. Both Brandt matrices are reduced modulo two.
* Over $C_3\times C_4$, order the vertices of $B_{37}(2)$ with the loop vertex first. Give the loop tag $(2,1)$, the two spokes $(1,2),(1,1)$, and the double edge tags $(0,0),(0,3)$. Use the same tags in both directions. Take $B$ scalar with tags $(0,0),(1,3),(2,3)$. This construction checks the multiplicities against the computed integral Brandt matrix.
* The IBM instance over $C_6\times C_6$ has $A=x^3+y+y^2$, $B=y^3+x+x^2$.
* The two 60-qubit codes use $A=I+Mx$, $B=I+M^2x^2$ over $C_3$. For the barbell, $M$ joins two copies of the complete graph on $0,\ldots,4$, each missing edge $01$, by matching 0 and 1 to their counterparts. For the Paley replacement, for each pair of unequal indices put the edges across lobes if the difference is a nonzero square modulo 5, and within lobes otherwise.

| Construction | $[[n,k,d_X,d_Z]]$ | $(w_X,w_Z)$ | $(g_X,g_Z)$ | $k\min(d_X,d_Z)^2/n$ |
|---|---|---|---|---|
| Noncentral 73 | $[[72,8,8,8]]$ | $9,9$ | $4,4$ | $64/9$ |
| Central 37 | $[[72,4,8,8]]$ | $6,6$ | $6,6$ | $32/9$ |
| IBM BB | $[[72,12,6,6]]$ | $6,6$ | $6,6$ | $6$ |
| Paley replacement | $[[60,8,6,6]]$ | $10,10$ | $4,4$ | $24/5$ |
| Barbell | $[[60,12,4,4]]$ | $10,10$ | $4,4$ | $16/5$ |

**Exhaustiveness.** The verifier computes binary ranks by pivot elimination. For each threshold $j=1,2,\ldots$ it tests supports of size $\lceil j/2\rceil$ against one representative per $H_Z$-syndrome of supports of size at most $\lfloor j/2\rfloor$. Initially only the empty support is stored. For odd $j$ the table stays frozen. For even $j$ it also admits new representatives as it goes. Equal syndromes imply a cycle, and reduction of the symmetric difference by the $H_X$ row basis tests whether it is a boundary. If two same-syndrome supports differ nontrivially, at least one differs nontrivially from any representative of their syndrome. Every weight-$j$ support splits into two disjoint supports of the tested sizes. Induction on $j$ therefore certifies the first nontrivial collision as a minimum. There is no transitivity assumption or heuristic pruning. The transcript gives both logical supports in zero-based coordinates with the group index fastest. For instance the IBM X support is $\{0,3,6,12,27,30\}$. For girth, two rows sharing two columns witness a 4-cycle. In their absence three rows meeting pairwise with empty triple intersection witness a 6-cycle.

### Repaired eigenvector obstruction and exact barbell law

Write $R=\mathbb F_2[x]/(x^m-1)$, where multiplying a column by $x$ advances its coefficient position, and let $f^*=f(x^{-1})$. Suppose $P=\sum M_i^t x^i$, $Q=\sum N_i^t x^i$ and $u$ is a simultaneous eigenvector of the transposed coefficients with scalar polynomials $a,b$. Suppose $w$ is a simultaneous eigenvector of the original coefficients and $u^tw=1$. Pairing $u$ against each matrix applied to $w$ forces matching eigenvalues. Then
$$
 b\alpha+a\beta=0,\quad a^*\gamma+b^*\delta=0,\quad
 [x^0](\alpha^*\gamma+\beta^*\delta)=1
$$
give logicals $(u\alpha,u\beta)$ and $(w\gamma,w\delta)$ with nonzero binary pairing. Here coefficient extraction uses residues modulo $m$. The first two equations give the cycle conditions and the third excludes boundaries by orthogonality. Thus
$d_X\le |u|(|\alpha|+|\beta|)$, with bars denoting Hamming weight. A useful sufficient condition is $a=f\alpha,b=f\beta$ before reduction, $f(1)=0$, $\alpha(1)=1$. Take $\gamma=1+x+\cdots+x^{m-1}$, $\delta=0$. Bounded supports of $\alpha,\beta$ give a bound independent of $m$.

Overlap of base eigenvectors alone is insufficient. The uncancelled pair $(au,bu)$ is itself a boundary. For $A=B=\operatorname{diag}(1,0)$, even with $k=2$ and $u=w=e_1$ in one-based indexing, every X cycle on that eigenline is a boundary. Tensoring with an identity preserves the failure.

For the barbell take $u=e_2+e_3,w=e_2+e_4$ in one lobe (indices start at 0). Equal closed neighborhoods within $\{2,3,4\}$ give eigenvalue 1 for both $M,M^2$. If $B=I+M^2x^s$ in the tag convention, $a=1+x,b=1+x^s$. Taking $f=1+x$ gives $d_X=d_Z\le 2(1+s)$ for $s=1,2$, all $m\ge2$, including $m=2,s=2$ when $b=0$ in $R$. The two bounds depend on the relative shifts. No orbit assumption enters them. The check weight is 10 for both choices.

**Stronger exact result.** For $s=1$ the distance is always 4. For $s=2$ it is 2 at $m=2$, 4 at $m=3,4$, and 6 for $m\ge5$. The finite search proves these values through $m=8$. For larger $m$, every syndrome column has odd weight 5, hence every cycle has even weight. At $s=1$ there are no equal columns. The singleton in the starting slice determines the start and the vertex, and the four entries in the next slice distinguish $M e_i$ from $M^2 e_i$.

For $s=2$ one has $Q=P^2$. An X cycle $(r,t)$ of weight at most 4 has $P(Pr+t)=0$. The vector $Pr+t$ occupies at most $2|r|+|t|\le 8$ slices. A missing slice forces a vector in $\ker P$ to vanish by the recurrence $z_j=M z_{j-1}$, so $t=Pr$. One bit of $r$ gives five bits of $t$. Two bits give at least four bits of $t$, since distinct columns of $P$ overlap in at most three positions (at most one for different starting slices). For three or four bits of $r$, start just after a gap. The first occupied slice contributes its full weight to $Pr$. To obtain total weight at most 4 it must be a singleton and $r$ must have weight three. The next slice would then need four more bits of $r$ to cancel its image. All cases exclude a nonzero cycle of weight below six.

### Exact central girth criterion

Let each $S_{ij}$ be the support of the corresponding entry of $A$ in the group algebra. Let $T$ be the support of the scalar $B$, of size three, and let $\Delta(T)$ consist of ordered differences of distinct elements. The simple Tanner graph has girth at least six if and only if all three conditions hold.

1. For each pair of base rows $i,i'$, including $i=i'$, list $a-b$ for each column $j$, $a\in S_{ij},b\in S_{i'j}$. Omit the pairs $a=b$ only if $i=i'$. The resulting list for this row pair must have no repeated element.
2. The six ordered differences of $T$ are distinct.
3. Every $\Delta(S_{ij})$ is disjoint from $\Delta(T)$.

Indeed rows $(i,g),(i',g')$ share an A-column exactly once for each listed occurrence of $g'-g$. For a fixed column the lifted position determines both tags uniquely. Distinct rows with equal base index require nonzero difference. Different base rows allow zero difference. The B-column intersection is empty unless $i=i'$, and in that case it counts the occurrences from $T$. Two common columns are therefore exactly the union of the three failure cases. The same criterion works for $H_Z$ since transposition preserves pure 4-cycles and the mixed condition survives negation and transposition of the tag sets. For a scalar triple, the absence of 4-cycles even forces girth exactly six. For three distinct tags $a,b,c$, rows at $0,a-b,c-b$ in a single block meet cyclically at the three distinct columns $a,a-b+c,c$.

Condition 2 by itself requires at least seven group elements, since none of its six differences is zero. The use of supports matters. Repeated raw shifts cancel in pairs over $\mathbb F_2$, changing degrees. For instance, on $C_7$ a doubled zero shift in $A$ vanishes and $T=\{0,1,3\}$ alone still has girth six. Keeping parallel edges instead gives a multigraph with a 2-cycle. The verifier tests 658 normalized two-tag versus three-tag configurations on $C_6,C_7,C_8,C_9,C_2\times C_4$ and isolates each of the three failure modes. The order bound with any genuine multi-edge tightens from 8 to **9**. Its two opposite differences have to be distinct by condition 1 and outside the six by condition 3. Including zero gives at least nine elements. On $C_9$ take $T=\{0,1,3\}$ and an A-doubleton $\{0,4\}$. A Brandt example at order 9 is obtained by assigning the loop and both spokes tag 0, and the double edge tags 1 and 5 in $B_{37}(2)$. The pure differences for the loop row versus a spoke row are $0,-1,-5$, and those between the two spoke rows consist only of 0.

### Scalar ceiling, exact repair and a counterexample within the Brandt family

Let $Q=bI_h$ using the column action in the group algebra, $K=\ker Q$. A single-block cycle $(r,0)$ with $r\in K$ is a boundary exactly when $r\in PK$. Thus the single-block subspace of $\mathcal H_X$ is $K/PK$. If $k>0$ then $K/PK\ne0$. Indeed, if $P$ is invertible on $K$, split the whole block space by the stabilized kernel and image of $P^N$ for sufficiently large $N$. Both summands are $Q$-invariant. On the first $Q$ is injective since $K\cap\ker P^N=0$, hence invertible. On the second $P$ is invertible. On either summand every cycle $Qr+Pt=0$ is a boundary $(Pv,Qv)$, taking $v=Q^{-1}t$ or $P^{-1}r$, respectively. This would imply $k=0$.

**Corrected bound.** If $k>0$ and minimum words span the scalar kernel, some $e_i\otimes c$ of scalar minimum weight survives modulo $PK$, and $d_X\le d_{\rm cl}(\ker b)$. More generally any spanning set of the scalar kernel gives an upper bound by its largest weight. The verifier enumerates every nonzero scalar word for the five distinct triples in the six cited lifts, always including tag $(0,0)$.

| Group | Other tags | Nonzero scalar words | Weight of each |
|---|---|---:|---:|
| $C_3\times C_4$ | $(1,3),(2,3)$ | 3 | 8 |
| $C_3\times C_5$ | $(1,2),(2,0)$ | 3 | 10 |
| $C_3\times C_8$ | $(1,1),(2,4)$ | 3 | 16 |
| $C_3\times C_5$ | $(0,1),(1,3)$ | 15 | 8 |
| $C_3\times C_4$ | $(1,1),(2,1)$ | 3 | 8 |

Thus the same group and triple size can give different scalar distances. For all six lifts the verifier also constructs the tagged matrices, using shifts in upper-triangular order after taking the lexicographically largest simultaneous permutation of the derived Brandt matrix. It checks $k=4$ for the three lifts of 37 and $k=8$ for 61, 73 and 97, and weight and girth six throughout. Each has an explicit surviving scalar minimum word in the transcript. For the three lifts of 37 every candidate on the loop vertex is a boundary. The survivors use a different vertex. These scalar witnesses provide upper bounds, with equality proved here for the 72-qubit instance.

**Falsification of the unconditional ceiling.** Use the same loop-first $B_{37}(2)$ and
$$
 R=\mathbb F_2[x,y]/(x^{219}-1,y^{107}-1),\qquad
 b=1+x+x^{65},\quad D=x^3+y,\quad
 P=\begin{pmatrix}1&1&1\\1&0&D\\1&D&0\end{pmatrix},
 \qquad Q=bI_3 .
$$
This is a symmetric assignment of tags to the computed integral graph. Every check has weight six. The scalar differences are $\pm1,\pm64,\pm65$ in the first coordinate. The double-edge differences have nonzero second coordinate, and the loop-row versus spoke-row differences are $0,(-3,0),(0,-1)$. The three conditions give girth six. We prove the exact parameters
$$
 [[140598,4,106,106]],\qquad d_{\rm cl}(\ker b)=84 .
$$

First, in $R_x=\mathbb F_2[x]/(x^{219}-1)$, the scalar kernel $V=\ker b$ has dimension 11. With $\omega^2+\omega+1=0$ its nonzero words have the following exhaustive histogram, reported as (weight, multiplicity).
$$
\begin{array}{c|l}
 c(\omega)=0 &(84,73),(108,219),(120,219)\\
 c(\omega)\ne0 &(106,657),(110,657),(118,219),(146,3)
\end{array}
$$
This finite certificate uses binary elimination on multiplication by $b$, all $2^{11}-1$ nonzero basis sums, and evaluation by the cycle $1,\omega,1+\omega$. Adding the $y$ coordinate gives independent copies for each slice, keeping minimum 84.

Both periods are odd, so extension to an algebraic closure splits the group algebra into one field coordinate per pair of roots. A component with $b\ne0$ or $\det P=D^2\ne0$ has zero homology by invertibility. Common zeros satisfy $x^3=y$, hence $x^3=1$ since $\gcd(219,3\cdot107)=3$. The scalar excludes $x=1$ and vanishes on the two primitive cube roots. At either remaining point $y=1$ and $P$ has rank two, kernel spanned by $u=(0,1,1)^t$, and image equal to $\ker u^t$. A cycle $(r,t)$ contributes one dimension from $u^t r$ and one from $t\in\ker P$ at each point. Extension of scalars preserves dimension, so $k=4$. For binary vectors the two points are conjugate.

Suppose a nontrivial cycle has weight less than 107. Translate so the $y^{106}$ slice of $t$ is empty. At $x=\omega$, the equation $Pt=0$ holds for all $y$ roots, and $P$ is invertible except at $y=1$. Consequently $t(\omega,y)$ has constant coefficients in $y$, being a multiple of $1+y+\cdots+y^{106}$ in each component. The gap forces $t(\omega,1)=0$. Nontriviality now requires $u^t r(\omega,1)\ne0$.

Project the cycle equation using $u^tP=D u^t$, obtaining
$$
 b u^t r+(x^3+y)u^t t=0 .
$$
In representatives of $y$-degree at most 106 this equality holds in the polynomial ring $R_x[y]$ itself, because the missing last slice prevents wraparound. Substitution $y=x^3$ is therefore legitimate here. It gives $c=u^t r(x,x^3)\in V$ with $c(\omega)\ne0$. Projection and substitution can only merge or drop bits, so $|r|\ge |c|\ge106$. Conversely place one weight-106 such word in the second component of $r$ in slice zero and take $t=0$. Its evaluation survives, proving the upper bound. The inversion and half-swap duality finishes the Z case. This failure of the universal scalar ceiling occurs even with nonzero $k$, symmetric tags, a genuine degree-three Brandt base, check weight six and girth six.

## Pillar 2. Two independent certifications of the twists

### Relative homology, signs and operators

For a prime $p$ let $M$ denote weight-two rational modular symbols, equivalently relative homology of $X_0(p)$ with endpoints at the cusps. A generator $[c:d]$ is the oriented path $\{g0,g\infty\}$ for a determinant-one matrix with that projective bottom row modulo $p$. Use lifts $\left(\begin{smallmatrix}0&-1\\1&d\end{smallmatrix}\right)$ and $I$ for $(1,d)$ and $(0,1)$ respectively. By the [Manin presentation and Heilbronn action](https://www.wstein.org/books/modform/modform/modular_symbols.html) one quotients the $p+1$ generators by
$$
 [c:d]+[d:-c]=0,\qquad
 [c:d]+[d:-c-d]+[-c-d:c]=0 .
$$
These are reversal and the boundary of a Farey triangle, the latter using the order-three generator, sometimes called $T$ in this convention. Indices $0,\ldots,p-1$ refer to $(1,d)$ with $d$ equal to the index, and index $p$ refers to $(0,1)$. The transcript lists the free indices before printing coordinates. The code takes the full quotient by sparse rational elimination, then checks the relations on all reduced generators. Complex conjugation on the curve is $z\mapsto-\overline z$. It sends $[c:d]$ to $[-c:d]$ by conjugating $g$ by $\operatorname{diag}(-1,1)$. Both endpoint labels $0,\infty$ are fixed, with no extra reversal. In particular the boundary coordinate at infinity is $[c=0]-[d=0]$ modulo $p$. The relative boundary line is positive. Thus $M^-$ is already cuspidal, while $M^+$ contains the extra line. Here the superscripts refer to homology. Each cuspidal sign realizes one copy of the Hecke system of $S_2$, by the weight-two [integration pairing and eigenspace decomposition](https://www.wstein.org/books/modform/modform/weight_two.html).

The program induces the two involutions on the full quotient, using $z\mapsto-1/(pz)$ for Fricke. For $\ell=2,3$ it sums the right action on bottom rows of the integral matrices
$$
 \begin{pmatrix}a&b\\c&d\end{pmatrix},\quad
 ad-bc=\ell,\quad a>b\ge0,\quad d>c\ge0 .
$$
The search bounds $a,d\le\ell$ follow from $\ell\ge a+d-1$. On every generator the result must also equal direct application to the two endpoints of $z\mapsto \ell z$ and $z\mapsto(z+j)/\ell$ for $0\le j<\ell$, followed by path reduction. To reduce $\{\infty,x\}$ take successive continued-fraction convergents, starting with $1/0$. For an edge from $v/w$ to $x/y$ the determinant $\delta=xw-yv$ is $\pm1$. Multiplying the first column by $\delta$ makes the bottom row $(\delta y,w)$. Paths between arbitrary endpoints are differences of paths from infinity. The code checks descent, commutativity, involutions and the boundary functional.

| $p$ | $\dim M^-$ | $\dim M^+$ | Fricke on cuspidal minus |
|---|---:|---:|---|
| 47 | 4 | 5 | $-I$ |
| 59 | 5 | 6 | $-I$ |
| 71 | 6 | 7 | $-I$ |
| 73 | 5 | 6 | $-1$ three times, $+1$ twice |
| 97 | 7 | 8 | $-1$ four times, $+1$ three times |

For each level the characteristic polynomials of $T_2+jT_3$ agree with the independently generated Brandt pencil on the plus space, and with its constant line removed on the minus space. Testing $j=0,\ldots,h$ suffices by the coefficient degree bound $h$. The program separately compares the $T_2$ factors on the Fricke spaces with the opposite ramified signs. The Manin construction uses no quaternion data to compute its symbols, operators or paths.

### Winding and parity

For a fundamental discriminant $D$ coprime to $p$, put $m=|D|$, $\chi(n)=(D/n)$ and
$$
 w_D=\sum_{a=1}^m\chi(a)\{\infty,a/m\}.
$$
The symbol uses the full Kronecker convention at 2. For $m>1$ all terms with nonzero coefficient end at the cusp class of 0, and the character sum vanishes. Therefore $w_D$ is an absolute cycle. Translation by integers lies in $\Gamma_0(p)$, so changing $a$ to $-a$ gives $\iota w_D=\chi(-1)w_D$. This sign is negative for negative $D$. For the trivial character the verifier uses $(T_2-3)\{\infty,0\}$, killing the boundary without losing any cusp line since $|a_2|\le2\sqrt2<3$.

Here is the Birch-Stevens normalization directly. For the differential $2\pi i f(z)\,dz$ integrate to height $y>0$ above each endpoint. Summing the Fourier antiderivatives gives
$$
 \tau(\chi)\sum_{n\ge1}\frac{a_n\chi(n)}{n} e^{-2\pi n y}.
$$
Primitivity gives the finite Fourier transform, including the zero coefficients off the units. As $y\downarrow0$ the integrals converge by cuspidality. Integrating the twisted series vertically from $y$ to infinity and using its Mellin integral identifies the limit with $\tau(\chi)L(f\otimes\chi,1)$. The Gauss sum has squared absolute value $m$. Thus zeros in the indicated homology sign are exact central zeros. For $D=1$ the extra multiplier is $a_2-3$. For nonvanishing on a simple factor, an irreducible rational module of multiplicity one has no nonzero rational vector supported on a proper subset of its conjugate lines. Equivalently, the kernel on rational cycles of integration against one eigenform is Hecke-stable, and is proper on its corresponding sign factor by the nondegenerate period pairing. Consequently a nonzero projection proves nonvanishing for **every** conjugate of that orbit.

For completeness, let $\tau_a$ denote translation by $a/m$ as a matrix, and $F_N=\left(\begin{smallmatrix}0&-1\\N&0\end{smallmatrix}\right)$. Choose $b$ with $apb\equiv-1\bmod m$. Then
$$
 \tau_a F_{pm^2}=m
 \begin{pmatrix}(1+apb)/m&a\\pb&m\end{pmatrix}F_p\tau_b .
$$
The middle matrix lies in $\Gamma_0(p)$ and $\chi(a)=\chi(-p)\chi(b)$. The slash operator ignores the scalar. Summing and using the weight-two Mellin functional equation gives
$\epsilon(f\otimes\chi)=\epsilon(f)\chi(-p)$. This proves the root sign independently of the homology sign. At the three twist levels $\epsilon(f)=+1$ by the Fricke calculation.

### The quintic, quartic and twin cubics

At 59 the common minus polynomial of $T_2$ is
$$
 P_{59}=x^5-9x^3+2x^2+16x-8 .
$$
It is irreducible modulo 3 and has type $(1,1,1,2)$ at 61. The group contains a 5-cycle and a transposition. Conjugating that transposition around the cycle gives the edges of a connected graph since five is prime. Such transpositions generate $S_5$. At 47 the polynomial
$$
 P_{47}=x^4-x^3-5x^2+5x-1
$$
has types $(4)$ at 2 and $(1,3)$ at 3, giving $S_4$ as at 97. These are groups of normal closures.

| Level | $D$ | $\chi_D(p)$ | $\epsilon$ | Cuspidal winding result |
|---|---|---:|---:|---|
| 59 | $1,5$ | $+1$ | $+1$ | both nonzero, plus |
| 59 | $-19,-20,-359$ | $-1$ | $+1$ | all nonzero, minus |
| 59 | $-23$ | $+1$ | $-1$ | zero, minus |
| 59 | $97$ | $-1$ | $-1$ | zero, plus |
| 59 | $-2231=-23\cdot97$ | $-1$ | $+1$ | zero, minus |
| 47 | $1$ | $+1$ | $+1$ | nonzero, plus |
| 47 | $-7$ | $-1$ | $+1$ | nonzero, minus |
| 47 | $-15199$ | $-1$ | $+1$ | zero, minus |

In particular $+5$ is **split**, despite the common description of the controls as inert. The two genus factors at 59 are individually forced to vanish. Their product restores even parity. For each exceptional even twist the completed individual $L$-function is analytic at the center, with nonzero completion factors there. A zero of an even function about the center has order at least two. The Jacobian $L$-function factors over all conjugates by Eichler-Shimura, and twisting preserves this product. This gives unconditional **analytic** orders at least $10$ for $J_0(59)^{(-2231)}$ and $8$ for $J_0(47)^{(-15199)}$. No upper bound or Mordell-Weil conclusion follows.

At 71 the mass is $35/12$, $U=I_7$ and $W=\operatorname{diag}(3,6,6,6,6,2,6)$ in our enumeration. With the labels from the discovery map write
$$
 P_a=x^3-5x+3,\qquad P_b=x^3+x^2-4x-3 .
$$
Both are irreducible modulo 2 and have prime discriminant 257, hence full integral power bases and $S_3$ closure. They occur once each. If $x$ satisfies $P_a$ then $y=3-x-x^2$ satisfies $P_b$ and $x=y^2-3$. The code reduces both substitutions and both inverse identities. An earlier construction names the two generators in the opposite order. The shared field and even the repeated factor $(x^3-2x^2-16x+24)^2$ at 7 do not identify the eigensystems.

A vector $v$ has zero $a$-component exactly when $P_b(T_2)v=0$, since $P_b$ is invertible on the $a$-space. Exchange the letters for $b$. The untwisted cuspidal projection has both components nonzero. At $-119$ precisely the $a$-component vanishes, at $-287$ precisely the $b$-component. Both twists are inert and even. The vanishing threefold in each case has analytic order at least six and its companion has order zero.

### Independent Gross lattice and reduced-form check

Let $R_I=\overline I I/s_I$ be the right order. The trace-zero Gross lattice is
$$
 (\mathbf Z+2R_I)^0=\{2x-\operatorname{trd}x:x\in R_I\}.
$$
The kernel of this parametrization is $\mathbf Z$. Thus taking exactly one triple of imaginary coordinates modulo scalar translations enumerates it without duplication. The norm is four times the imaginary part's norm. The verifier counts all shells up to the bound directly, with raw count $r_I(n)$ at $n=|D|$. For fundamental $D$, such an element is the image of $\sqrt D$ in an optimal embedding. Indeed the scalar parity of $\operatorname{trd}x$ is fixed by $D$ modulo 4, so $(D+\sqrt D)/2$ maps into the order. The stabilizer under conjugation by units is the quadratic unit group of order $w_D^{\rm unit}=2$ except at $-3,-4$, where it is 6 and 4. Set
$$
 e_I(D)=w_D^{\rm unit}r_I(n)/u_I .
$$
The factor of two from the two orientations is retained. At an inert prime these orientations cannot be interchanged by a local unit, since conjugation acts trivially on the residue field of the local maximal order and the two embeddings induce distinct residue maps. Thus $e_I$ is even. The program also checks integrality, evenness and $\sum e_I=2h(D)$ against the independent form count for every inert discriminant in range.

We use Gross's prime-level special-value formula, [Proposition 13.5 as stated in Mao, Rodriguez-Villegas and Tornaría, §3, equation (3.1), auxiliary discriminant 1](https://arxiv.org/pdf/math/0606762#page=4). Only its vanishing criterion is needed. In our row convention a right eigenfunction $v$ has ideal-divisor coordinates proportional to $Wv$, by detailed balance. The theta coefficient is therefore proportional to $\sum_I v_I e_I(D)$. Its square up to a positive normalization detects $L(f,1)L(f\otimes\chi_D,1)$ for the inert negative fundamental twists at issue. Untwisted nonvanishing was proved in the other calculation. The annihilator of all cusp eigenfunctions is the line of primitive weights. In a single simple orbit, vanishing is thus equivalent to $e$ proportional to the diagonal of $W$. If so, $e/2$ is an integral multiple of that primitive vector, forcing $23\mid h(D)$ at 47 and $29\mid h(D)$ at 59. At 71 apply the two complementary polynomial tests to $(B_{71}(2)^t-3I)e$ to remove the Eisenstein line.

| $p,D$ | $h(D)$ | Raw counts $r$ | Orbit counts $e$ |
|---|---:|---|---|
| $47,-15199$ | 69 | $(36,36,36,36,36)$ | $(18,36,36,36,12)$ |
| $59,-2231$ | 58 | $(24,24,24,24,24,24)$ | $(12,24,24,24,8,24)$ |
| $71,-119$ | 10 | $(0,4,4,4,4,0,4)$ | $(0,4,4,4,4,0,4)$ |
| $71,-287$ | 14 | $(0,4,4,4,8,12,4)$ | $(0,4,4,4,8,4,4)$ |

For the class numbers enumerate $[a,b,c]$ with $|b|\le a\le c$, choosing $b\ge0$ on the ties $|b|=a$ or $a=c$. Since $n=4ac-b^2\ge3a^2$, the bounds in the program are exhaustive. For fundamental discriminants all such forms are primitive. Counting the two signs of positive $b$ only in the strict interior counts each reduced class once. Trial division proves $15199$ prime and $15199\equiv3\bmod4$. The class group has odd order $69=3\cdot23$, hence no nontrivial quadratic character and in particular no nontrivial genus character.

| Level and range | Inert fundamental | Divisibility candidates | Prime absolute values among candidates | Vanishing |
|---|---:|---:|---:|---|
| 47, $0<-D\le45000$ | 6689 | 187 | 58 | $-15199,-32959,-35583$ |
| 59, $0<-D\le45000$ | 6716 | 119 | 44 | $-2231,-25271$ |

The code evaluates the lattices even outside the sieve and verifies all five hits by Manin paths. The initial ranges $0<-D<10000$ at 47 and $0<-D<4000$ at 59 contain 1487 and 594 inert fundamentals. For $0<-D<1500$ at 71 the 219 inert cases give $a$ alone at $-119,-671,-739,-1271,-1367$ and $b$ alone at $-287$. Thus “first” refers to increasing absolute discriminant among negative inert fundamental discriminants at level 47. Split twists, other levels and historical priority are outside this statement.

## Pillar 3. Compact CFI, fixed constants and three mobile variables

**Verdict.** The seven finite thresholds and the all-clique theorem hold. The unrestricted universal statement fails. The exact theorems below specify the role of connectedness, fiber predicates and variable reuse.

### Structures and semantics

On a finite simple base $G$, a state over $v$ is an even subset $s$ of its incident edges. Write $s_e$ for its bit on edge $e$. A signing $b$ gives adjacency $A$ between $(v,s)$ and $(w,t)$ exactly if $e=vw$ exists and $s_e\oplus t_e=b_e$. The two inputs use no twisted edge and one twisted edge, respectively. There are no extra port vertices. For connected $G$ with an edge, the position of the twist is immaterial. Translating every state at a vertex by the same even set is a bijection toggling those edge signs. In particular a two-port translation moves one sign across a common endpoint. The line graph is connected, so any two signings of the same parity are equivalent by these translations.

Here $k^*$ is the least number of **fixed** constants for which a Boolean relation term can be nonempty for some tuple of constants in one input and empty for every tuple in the other. This is an existential prefix of $k$ pins, followed by a test using three reusable variables. It permits repeated pins. Comparing arbitrarily mismatched constants would be unsound. For example, two pins could just be adjacent on one side and nonadjacent on the other. We test both directions in the lower bound. We use binary relations, NOR, composition, adjacency and singleton diagonals $U_i$. Complement, intersection, union and the universal relation $J$ follow from NOR. Write $I$ for equality. When rows of $A$ are distinct of equal size, $I=\neg(A;\neg A)$ since the right side tests neighborhood inclusion. This holds for the regular witness lifts. It need not hold in general, so the verifier also tests the equality-free language directly.

For clarity, the exact pair refinement colors $(x,y)$ by the initial atomic data and then repeatedly by
$$
\left(c(x,y),\ \{(c(x,z),c(z,y)):z\in V\}\right).
$$
The palette is shared between inputs, and $z$ ranges only within its input. The braces denote a **set**. Each new cell is the old cell intersected with compositions or their complements for every ordered pair of old cells. Conversely, once stable, all unions of cells form a Boolean algebra closed under composition. Thus nonempty types agree exactly when every realized color occurs on both sides. Equality of cell counts alone would prove nothing. With $I$ available this is the no-counting three-variable test on these signatures. Converse is obtained recursively by reversing products since the generators are symmetric. Pin predicates and edges to pins are expressible by multiplying with $J$ and singleton diagonals. To see completeness, a formula with three free names is a Boolean combination of terms on at most two names, by induction through its quantified subformulas. Distribute into conjunctions before eliminating a variable $z$. Group the conjuncts on $(x,z)$ and $(z,y)$, compose these two groups, and intersect with those independent of $z$. Unary and nullary tests can be extended with $J$. This also explains the distinction from multiset 2-WL.

### Lower bound and repaired equalities

Put $s_2(G)=\min\{|S|:\operatorname{tw}(G-S)\le2\}$. For **connected** $G$ one always has $k^*\ge s_2(G)$, even with named fibers. For a proof, first recall why treewidth greater than two provides a subdivision of $K_4$. A 3-connected graph on at least four vertices contains one by taking a cycle after deleting $v$ and three internally disjoint paths from $v$ to distinct points of the cycle, by the fan lemma. For graphs without a $K_4$ minor, split at components or cut vertices, or in a 2-connected graph at a separating pair. Complete the pair to an edge on both sides. Each completed side is a minor by contracting a path on the opposite side. Induction and gluing decomposition bags on the separator give width at most two. Finally a $K_4$ minor gives a subdivision by taking in each connected branch set a tree joining the three contact points and its median, allowing zero length arms. The reverse obstruction follows from minor monotonicity and the clique bound.

Take any tuple of fewer than $s_2(G)$ pins on either side. Deleting its base sites leaves a $K_4$ subdivision. By even translations choose a bijection to the other graph whose only adjacency discrepancy lies over a single edge of this subdivision. Match the pins by this bijection. We describe an indefinite three-pebble strategy that preserves those matches. Just before placing a mobile pebble there are at most two stationary mobile sites. Delete occupied branch vertices from the abstract $K_4$, and remove each edge whose subdivided path has an occupied interior. The result on remaining branches is connected and has an edge, since the combined budget of vertex and edge deletions is at most two. Move the discrepancy to a subedge of a completely clear branch-to-branch path in this core. Each move through a free vertex uses a two-port translation there, preserving all current matches. Offer the resulting bijection before the new placement. Only one new site can land on the clear path, so the discrepancy cannot have both ends occupied. At the next turn it can still reach a free branch along that same path, going away from the possible new obstruction, even if one end of the bad subedge was hit. Thus it can return to the new connected core. This proves the induction and all partial isomorphisms, including equality. It even works for bijective pebble moves. The argument chooses the matching pin tuple after seeing the given tuple, as required by the fixed-constant test.

**Exact repair with named fibers.** For a connected base, add diagonal predicates for each fiber. Choose $s_2(G)$ pins over the deleted sites and ask for a section, one state per base site respecting all edges. The even input admits the zero section. In the odd input, summing all edge equations over $\mathbf F_2$ would equate zero to one. The test uses three reusable names after pinning. Root a width-two decomposition of the remainder, assign names injectively in each bag, retain names on its intersection with the parent, and quantify the new names locally. Conjoin the child tests, checking each site predicate and each edge constraint in a bag containing its unpinned endpoints. Edges internal to the pins are checked directly. This proves equality. If just one component of a disconnected graph is twisted, with named fibers one instead obtains the modifier of that component by applying both strategies there and the identity elsewhere. The connected result applies as well if the predicates are definable with the available variables and parameters on both inputs.

**A connected uncolored class.** The same upper bound holds without colors when $G$ is a core, meaning that every endomorphism is an automorphism. Drop the site predicates to ask for a homomorphism $G\to\mathrm{CFI}(G)$. Its projection to the base is an automorphism, whose inverse then yields a section. For a connected noncore with an edge, a non-surjective endomorphism misses a site. Move the twist onto an edge incident to that site. The endomorphism followed by the zero states is now a homomorphism into the odd input as well. Thus simply omitting the colors loses this upper-bound proof. The explicit terms below handle several noncores. No equality for every connected uncolored noncore is inferred.

**A connected noncore family with cut vertices.** Take a tree on $r\ge2$ nodes and replace each node by a disjoint $K_4$ with a designated hub. Add a bridge between hubs for each tree edge. The graph has width three, and $s_2=r$ since the disjoint cliques each need a deletion and removing all hubs suffices. It maps to a single $K_4$ by a proper four-coloring, so the core argument does not apply. Nevertheless $k^*=r$ without colors or equality.

Pin one state per node, requiring a triangle in its neighborhood by the nonemptiness of $B\cap B^2$ for $B=A\cap(A;U_i;A)$. Put $T=A\cap A^2$. This relation consists precisely of lifted internal edges, since each internal edge extends to a triangle by selecting the state at a third site with two prescribed ports and at least one free bit. Require $A\setminus T$ between pins for each tree edge, and $\neg(T;T)$ between pins at tree distance two, using singleton gates. Each pin then projects to a hub and extends to a local clique section. Its three internal bits sum modulo two to the sum of the six internal signs by summing the constraints at the three nonhubs. Thus any two such pins over the same hub agree in at least one of the three internal bits and have a common internal neighbor. The distance-two test therefore forces local injectivity of the projection on the tree. Every simple path maps to a nonbacktracking walk in a tree, so the projection is injective and hence bijective. Local sections now glue by the tested bridge constraints. This is impossible in the odd input, whereas all zero states work in the even input. For a three-node path the exact computation on 68 lift vertices finds 128 versus zero ordered pin tuples.

### Complete graphs

For $m\ge4$ fix $m-3$ pins. The gate $G_C$ intersects $J;U_i;A;U_j;J$ over $i<j$, with empty intersection $J$. Define
$$
 D_C=I\cap\bigcap_i (A;U_i;A),\qquad B=D_C;A;D_C,\qquad
 \Phi_m=G_C\cap B\cap(B;B).
$$
In $K_m$ each fiber has $2^{m-2}$ states. No two states in a fiber have identical rows, since changing any bit changes the allowed half of the neighboring fiber. Different fibers have different missing fibers. The equality term therefore works.

Fixing a clique determines every remaining state's port to each pinned site. Its free ports now have a specified sum, possibly odd. Translate the free coordinates at each site by a string of that parity to restore the even convention. The residual signing has the original total parity. Indeed, the sum of forced bits on the remaining side of the cut equals the sum of the cut signs plus the sum of signs inside the clique, by evenness at its vertices. This is precisely the parity change on the remaining edges. This proves the neighborhood induction, including a single pin. The final three-site lift has two states per site, each linked by a matching to each other site. Going around the triangle preserves the state in the even case and swaps it in the odd case. These are two triangles and a six-cycle. Hence the term has 12 ordered pairs versus zero for every clique. Noncliques always fail the gate. Cliques of the required size exist by extending one site at a time with at least one free port. Since $s_2(K_m)=m-3$, the bound is sharp. Even with all names mobile, $m-1$ pebbles fail on this base. When one moves, at least two sites are free, so the defect can be kept on their edge by the same strategy in the complete graph.

The verifier checks all unordered pin cliques through one initial lift vertex on each side. The numbers for $m=4,5,6,7$ are $1,16,320,10240$ on lifts of size $16,40,96,224$. Base permutations can be lifted by correcting signs, and any desired even change at one site extends using cycles through that site. Thus the initial vertex is immaterial. For $K_6$ the reported three pair types omit a distinction.

| Two ordered pins on the 96-vertex lift | Common stable cell count |
|---|---:|
| Coincident | 50 |
| Same site, port distance 2 | 184 |
| Same site, port distance 4 | 135 |
| Distinct sites, adjacent | 332 |
| Distinct sites, nonadjacent | 332 |

All ties are joint refinement checks. For the same site, permute the differing ports and translate the first state. At distinct sites the prescribed translations agree with the required edge-sign change exactly when adjacency statuses match. The remaining parity equations are solvable on the connected complement of the two sites. Their total parity is zero and a spanning tree solves them from leaves inward. This gives the stated orbit coverage.

### Nonclique witnesses and falsification tests

Let $N(U)=I\cap(A;U;A)$ for any diagonal $U$, identifying diagonals with vertex sets. A nonemptiness gate for $R$ means intersecting with $J;R;J$. All powers here are Boolean products. The verifier evaluates the following formulas by endpoint sets, testing every ordered tuple including repeats. No formula consumes counts.

* On $K_{2,3}$ use $\neg((A^4\setminus A^2);J)$. Exactly eight rows survive in the even input and none in the odd. This also follows because two degree-three base sites have matched port strings of mutually even difference in the first input. Such strings always agree somewhere. In the second input each string has a fully opposite one across the two sites after adjusting for signs. The two states over each degree-two site have disjoint neighborhoods in both inputs. In each disjoint case a length-four path exists via a different state or site. The separate stable cell counts are 9 and 5 without equality, 10 and 5 with it.
* On $K_{3,3}$ pin $U$, set $L=N(U)$ and $D=N(L)\setminus(L\cup U)$. Use
  $$(D;\neg((A;L;\neg A)\cup(\neg A;L;A));D)\setminus I.$$
  This selects distinct vertices of the second sphere agreeing on all neighbors in $L$. Each first pin gives 8 versus zero. Unpinned refinement ties at 4 cells.
* On $Q_3$ pin $U,V$ and gate on $U;\neg(I\cup A\cup A^2);V$. Put $S=N(U)\cup N(V)$, $B=S;A;S$, $C=B^2\setminus I$, $D=(B;C)\setminus B$. Use $D^2\setminus I$ with the gate. For every first pin the term is empty on the even input. On the odd input precisely the four states over the antipodal base site yield 12 ordered pairs each. The guard alone need not identify antipodal sites. One fixed pin ties at 24 cells.
* On Petersen pin $U,V$, put $L=N(U)$, $M=N(V)$, $C=L\cap M$, $X=L\setminus M$, $Y=M\setminus L$ and $F=I\setminus(U\cup V\cup L\cup M)$. Gate on the three relations $U;\neg(I\cup A);V$, $C$, and $X;A;Y$. Set $Q=F\cap N(C)$, $R=F\cap N(X)\cap N(Y)$, and $P(X,Y)=R;A;X;A;Y;A;R$. Use
  $$\big(P(X,Y)\cap P(Y,X)\cap(A;Q;A)\big)\setminus I$$
  with the gates. For every first pin the 24 states over distinct nonadjacent base sites each give 8 ordered pairs in the even input. All other tuples and the entire odd input give zero. Omitting $A;Q;A$ gives precisely the same 24 successes of size 8 on both sides. One pin ties at 53 cells. Adjacent lift pins tie at 172. Deleting adjacent **base** sites always leaves width three, hence a $K_4$ minor, so no test with such fixed sites can force separation. Deleting distinct nonadjacent sites leaves width two. These are base-site statements, since nonadjacency in the lift alone also permits, for example, two states of the same site.

The independent width computation tries each possible first vertex, makes its surviving neighbors a clique, deletes it and minimizes the maximum of its degree and the recursively obtained width. An elimination order gives a decomposition by attaching the eliminated vertex to a bag containing its surviving neighbor clique. Conversely in a reduced tree decomposition a vertex unique to a leaf bag can be eliminated with all neighbors in that bag. This proves the recurrence. Minimizing deletions for widths two and one gives $s_2$ and the feedback vertex number, respectively.

| Base | Treewidth | Feedback vertex number | $s_2$ | Exact fixed-pin $k^*$ |
|---|---:|---:|---:|---:|
| $K_{2,3}$ | 2 | 1 | 0 | 0 |
| $K_4$ | 3 | 2 | 1 | 1 |
| $K_{3,3}$ | 3 | 2 | 1 | 1 |
| $Q_3$ | 3 | 3 | 2 | 2 |
| $K_5$ | 4 | 3 | 2 | 2 |
| Petersen | 4 | 3 | 2 | 2 |
| $K_6$ | 5 | 4 | 3 | 3 |
| $K_7$ | 6 | 5 | 4 | 4 |

**Repairs and boundaries.** The feedback claim for $K_{2,3}$ is erroneous. Deleting one vertex of the part of size two leaves a star. Instead join two disjoint triangles by one bridge. The feedback number is two, width two and equality-free refinement separates with no pin. A regular degree-two control, $C_6$, also separates with no pin, as the two lifts are disconnected and connected respectively. Connectivity at this fixed size is tested by a bounded disjunction of walk lengths.

For an unrestricted graph the parity of signs is a componentwise invariant. Take $K_4\sqcup K_2$, twisting the lone $K_2$ edge. The odd lift has two isolated vertices, detected by $\neg(A;J)$, and the even lift has none. Thus $k^*=0<1=s_2$. Even a cubic example exists. Take $K_4\sqcup\text{Petersen}$ with the twist on the $K_4$ component. The modifier is additive, hence three. Unpinned closure ties at 10 cells. The one-pin $\Phi_4$ works since the Petersen component is triangle-free under projection, giving $k^*=1$. Thus a rule for all disconnected graphs based on the modifier of the entire graph is false.

Finally, allowing the pins themselves to be **rebound** changes the problem even on the connected cubic cube. Four mobile variable names suffice. Ask for four distinct vertices such that every pair has a common neighbor, the first three have a common neighbor, and the other three triples have none. In each common-neighbor subformula rebind an unused name locally. Exhaustive four-subset evaluation, allowing the distinguished triple in any position, gives zero versus 256 subsets. Three variables fail by the lower bound. Thus the mobile-variable excess over three is one here, while the fixed-pin threshold is two. The two conventions must be kept separate.

## Pillar 4. Robin precision, Kesten-McKay moments and conference lifts

### Exact kernels and the meaning of the boundary

Use indices $0\le i,j<N$, $N\ge1$. Write $r=q^{-1},\ a=q-1,\ b=q+1,\ D=aN+b,\ s=a^2/q$. The probability interpretation here takes real $q>1$. Let $L$ have diagonal 2 and nearest-neighbor entries $-1$, let $E=[e_0,e_{N-1}]$, and set
$$
 M=L-rEE^t,\qquad K_{ij}=r^{|i-j|},\qquad G=\tfrac b2 I-\tfrac a2 K.
$$
The two columns of $E$ coincide when $N=1$. Applying both endpoint corrections is essential.

To identify exactly which Kesten-McKay matrix is being tested, put $x=2\sqrt q\cos\theta$ in the density
$$
 \frac{b\sqrt{4q-x^2}}{2\pi(b^2-x^2)}\,dx,\qquad |x|\le2\sqrt q.
$$
The resulting measure on $[0,\pi]$ is $(q/a)(1-\cos2\theta)P_r(2\theta)\,d\theta/\pi$, where $P_r(t)=1+2\sum_{j\ge1}r^j\cos jt$ by summing the geometric series. Its even Fourier moments are $c_0=1$ and
$$
 c_k=(q/a)(r^k-(r^{k-1}+r^{k+1})/2)=-ar^k/2\qquad(k\ge1).
$$
Reflection kills the imaginary parts. Thus $G$ is the Toeplitz Gram matrix for the exponentials $e^{2ij\theta}$. A change of basis can introduce extra boundary terms.

**Precision theorem.** Over $\mathbb Q(q)$,
$$
 (M+sI)K=(q-q^{-1})I,\quad [M,K]=[M,G]=0,\quad
 G^{-1}=\frac2b(I+sM^{-1}).
$$
For an interior row of $q(M+sI)$, the diagonal is $q^2+1$ and neighbors have coefficient $-q$. Off the diagonal the two ratios in a column of $K$ are $q,r$, giving zero. On the diagonal both ratios are $r$, giving $q^2-1$. At an endpoint the diagonal is $q^2$, and the single ratio is $q$ off the diagonal or $r$ on it. These are exactly the two rows for $N=2$. For $N=1$ the sole entry is $q^2-1$. Transpose to obtain commutation, then multiply out $(M+sI)G=bM/2$. This precision agrees with the stationary unit-variance AR(1) quadratic form $x_0^2+\sum_{i=1}^{N-1}(x_i-rx_{i-1})^2/(1-r^2)$.

For $l=\min(i,j), h=\max(i,j)$ the Green function is
$$
 (M^{-1})_{ij}=\frac{(q+al)(q+a(N-1-h))}{aD}
 =\frac{(l+1)(N-h)}{N+1}+\frac1{2a}
 +\frac{(N-1-2i)(N-1-2j)}{2(N+1)D}.
$$
The left linear solution $u_i=q+ai$ obeys $u_{-1}=ru_0$, and its reflection gives the right solution. Their discrete Wronskian is $a(2q+a(N-1))=aD$, which gives unit jump at the source. Equivalently, the first term of the expanded answer is the Dirichlet inverse $L^{-1}$, by the same linear interpolation. The two eigenvalues of $qI_2-E^tL^{-1}E$ are $a,D/(N+1)$ on the sum and difference directions. Inverting this two-dimensional correction gives the last two terms, of total rank two for $N>1$ and rank one for $N=1$. The determinant lemma yields $\det M=aD/q^2$. For the singleton, $K=G=[1]$ and $M=[2-2r]$. For $N=2$ the two eigenvalues of $M$ are $1-r,3-r$. For $N=3$ the middle entry remains 2. Evaluation is constant in the number of arithmetic operations **per entry**. Writing a dense inverse takes quadratic output size.

**Domain and negative controls.** Subtracting $r$ times each preceding row from the next, bottom up, gives $\det K=(1-r^2)^{N-1}$. The preceding identities give $\det G=b^{N-1}D/(2q)^N$. The rational identities specialize wherever their denominators and required determinants are nonzero. For $N\ge2$, $q=1$ gives singular $K,M$ and $G=I$. For the same sizes, at $q=-1$ both $K,G$ are singular. At $q=(N-1)/(N+1)$ the linear vector $q+ai$ is a nonzero null vector of $M,G$. Zero is excluded as a value of $q$. Stationary real AR(1) requires $|r|<1$, while this Kesten-McKay derivation uses $0<r<1$. The commutator identity itself extends to every nonzero $q$.

Removing the scalar shift breaks the precision equality for $q>1$ and **never** changes a commutator. For arbitrary diagonal boundary errors $F$, $[F,K]_{ij}=(F_{ii}-F_{jj})K_{ij}$. Thus omitting both Robin corrections breaks commutation first at $N=3$, whereas perturbing only one end breaks it already at $N=2$. At $N=1$ all matrices commute.

The rank-one distinction also matters for Chebyshev polynomials of the second kind. For parity $t=0,1$ and $v_i=r^i$, the Gram matrix for $U_{2i+t}(\cos\theta)$ is
$$
 \frac q a(K-\nu vv^t),\qquad \nu=r^{t+1}.
$$
Indeed $\int U_{2k}=1+2\sum_{j=1}^kc_j=r^k$. The elementary sine product identity $U_mU_n=\sum_{j=0}^{\min(m,n)}U_{m+n-2j}$ gives the displayed geometric sum. As $K^{-1}v=e_0$, the inverse of the bracket is $K^{-1}+\nu e_0e_0^t/(1-\nu)$. This changes just one endpoint. For $N>1$ the corrected Gram matrix fails to commute with $M$, since $Mv=(q-r)e_0-sv$ is not proportional to $v$.

**Moment check.** For $x_i=i-(N-1)/2$, write $A=\mathbf1^tG^{-1}\mathbf1$ and $B=x^tG^{-1}x$. Reflection gives $\mathbf1^tG^{-1}x=0$, so $B$ is also the Schur complement obtained by removing the constant from the uncentered trend. Direct second differences with Robin ghost values give
$$
 M^{-1}\mathbf1=\frac{q(N+1)^2-(N-1)^2}{8a}\mathbf1-\frac{x^2}2,\qquad
 M^{-1}x=\frac{q(N+1)^3-(N-1)^3}{24D}x-\frac{x^3}6
$$
with componentwise powers. Put $S_2=N(N^2-1)/12,\ S_4=S_2(3N^2-7)/20$, the sums of the centered second and fourth powers. Substitution gives
$$
 A=\frac{N[a^2N^2+3(q^2-1)N+2(q^2+4q+1)]}{6qb},\quad
 B=\frac{N(N^2-1)}{360qbD}
 [a^3N^3+6a^2bN^2+a(11q^2+38q+11)N+6b(q^2+8q+1)].
$$
The executable checks 14 cleared polynomial identities using sparse arithmetic in $\mathbb Q[q,N]$, then direct matrix products, both parity corrections, both moments and the boundary update for every $1\le N\le14$ and $q\in\{2,3,\ldots,11,3/2\}$ (154 cases). It also tests the singular linear vector for $2\le N\le6$.

### Conference lifts for all Paley primes

Let $H$ be a symmetric zero-diagonal adjacency matrix of order $m$, with $J$ the all-ones matrix. The construction is
$$
 A=\begin{pmatrix}J-I-H&H\\ H&J-I-H\end{pmatrix}.
$$
Its degree is **$m-1$**. The equal and opposite coordinate subspaces carry $J-I$ and $S=J-I-2H$, respectively. If $H$ has strongly regular parameters $(m,(m-1)/2,(m-5)/4,(m-1)/4)$, common-neighbor counts give $S\mathbf1=0, S^2=mI-J$.

For the Paley graph on $\mathbb F_p$ take differences that are nonzero squares. The quadratic character $\chi$ is even for $p\equiv1\pmod4$. Then $S_{ij}=-\chi(i-j)$, with diagonal zero. For $i\ne j$, the map $z\mapsto (z-i)/(z-j)$ bijects the field minus $j$ with the field minus 1. Its character sum is $-1$, equal to the inner product of rows $i,j$. The squared row norm is $p-1$. This proves the same identities directly.

The zero trace of $S$ forces equal multiplicities for the nonzero roots. The lift has spectrum
$$
 (m-1)^1,\quad (-1)^{m-1},\quad 0^1,\quad
 (+\sqrt m)^{(m-1)/2},\quad (-\sqrt m)^{(m-1)/2}
$$
where superscripts denote multiplicity. Its unique top eigenvalue gives connectivity. The strict Ramanujan inequality is $m<4(m-2)$, valid from $m=5$ onward. At 5 the comparison is $5<12$, at 25 it is $25<92$. There is no large-prime failure. Equivalently every nontrivial factor $1-\lambda u+(m-2)u^2$ has conjugate roots of modulus $(m-2)^{-1/2}$. This argument applies to every base with the stated parameters. The program constructs and tests the full lifts for primes $5,13,17,29,37$ and all the following representatives.

### Independent enumeration of the fifteen Paulus bases

Here is the completeness argument for the finite search. The bases under consideration have parameters $(25,12,5,6)$. The complement has those same parameters. For any 5-clique, the numbers $t$ of neighbors in it over the 20 outside points satisfy $\sum t=40,\ \sum t(t-1)=40$, by counting incidences and ordered pairs. Therefore $\sum(t-2)^2=0$. Every outside point meets it in two neighbors, and meets any independent 5-set in three neighbors.

* **Case 1. Assume every 4-clique extends to five.** The five common neighbors of any edge cannot be independent by the preceding count. Some 4-clique therefore contains that edge. Two distinct 5-cliques on the edge would share at least three points, since each would use a triple in the same five common neighbors. This contradicts the outside count. Thus the 5-cliques are lines covering each edge exactly once. Each point lies on three lines and there are 15 lines. A point off a line meets it along two distinct lines, leaving a unique line through that point disjoint from the first. Consequently the lines disjoint from a given line partition its complement and form with it a parallel class. The other lines fall into two further classes. Labeling these classes rows, columns and symbols gives a Latin square. Permuting the labels makes the first row and column increasing. The verifier enumerates all 56 reduced squares directly.
* **Case 2. Assume some 4-clique fails to extend.** Pass to the complement, obtaining an independent 4-set that fails to extend. Adjoin to its Seidel matrix a distinguished row and column with all off-diagonal entries $+1$, obtaining a symmetric conference matrix $C$ of order 26 with $C^2=25I$. The distinguished index and the four points form a positive principal block $J_5-I_5$. No outside row is constant on that block. Simultaneously negate each outside row and its column if necessary so that the row has positive sum on the five positions. Write
$$
 C=\begin{pmatrix}J_5-I_5&B^t\\B&F\end{pmatrix}.
$$
Each row of $B$ misses one or two labels, meaning that these entries are negative. Write $P_i$ for its missed set, $r_i=|P_i|$, $s_i=5-2r_i$. Since $B^tB=24I-3J$, $\sum s_i^2=45$ yields three rows missing one label and eighteen missing two. Let $n_j$ count the former missing $j$, $x_j$ all rows missing $j$, and $n_{jk}$ the rows missing both. Two columns differ in twelve places, so $x_j+x_k-2n_{jk}=12$. Summing over $k\ne j$, with $\sum x_j=39$, gives $x_j=9-2n_j$ and $n_{jk}=3-n_j-n_k$. Up to relabeling, the three single misses are $000,001,012$.

For completeness, the precise pruning equations in the latter case follow. Write $d_i$ for the number of positive neighbors in $F$, $k_i$ for the number among the first three, and $e_{ij}=[F_{ij}=1]$. The equation $FB=B-BJ$ summed across labels gives $2d_i-20+2\sum_{j:r_j=1} F_{ij}=-4s_i$. Thus $d_i=6-2k_i$ for a single miss and $11-2k_i$ for a double miss. Orthogonality of two outside rows requires exactly
$$
 \frac{d_i+d_j-2e_{ij}-12+r_i+r_j-2|P_i\cap P_j|}{2}
$$
common positive neighbors in $F$, by comparing signs on the nineteen remaining outside positions. A positive edge between single misses makes this quantity negative. Hence each single miss has six positive neighbors among the eighteen, and two such supports intersect in one position for different labels and zero for equal labels. The individual columns of $FB=B-BJ$ require a row to have $(2d_i-3+s_i)/4-n_j$ positive neighbors missing label $j$.

These equations suffice to reproduce the enumeration. Enumerate the three supports, sorting within each repeated pair type and identifying only permutations of the five labels and three rows that preserve incidence. For a double miss, the remaining support size is $11-3k_i$. Enumerate subsets of that size, filtering by each label count and each common-neighbor requirement against the three fixed rows. Branch on the shortest remaining list. After each choice enforce symmetry and the required intersection against each unchosen row. No necessary case is discarded. The completion counts after these reductions are respectively **992, 21 and 144**. The program checks conference orthogonality again on every candidate.

Finally, any distinguished vertex $h$ can be normalized to all positive off-diagonal entries. The resulting adjacency on the other vertices has edge $xy$ precisely when $C_{xh}C_{xy}C_{yh}<0$. This removes the arbitrary row and column sign changes. Include complements as well. For each pair of vertices record the sorted internal degrees of its common-neighbor set, then sort the incident records at each vertex and the resulting vertex records globally. Distinct records prove nonisomorphism. Equal records trigger an actual bijection search preserving adjacency and nonadjacency. An isomorphism at one distinguished vertex extends to the normalized conference matrices by adjoining that vertex, so all further choices of distinguished vertex and complement have already been covered for a repeated class. Exactly **15** distinct graphs survive, in agreement with the [Paulus classification summarized by Brouwer](https://aeb.win.tue.nl/graphs/Paulus.html). The verifier checks each graph's parameters and the symmetry, degree and spectral block identities of its 50-vertex lift.

## Replay and integrity

From the project root, these are the complete invocations on the final source. All three ran under Python 3.14.8. The verifier uses only `collections`, `fractions`, `functools`, `itertools` and `math`. A separate source inspection found ASCII throughout, no float or complex literals, no true division, no `assert` statements and no external input or network calls. Integer quotients use floor division for bounds and residue computations, with exact-divisibility checks where required. All verification guards remain active in optimized mode.

```sh
v=verify_qldpc_manin_s5_s4_cfi_modtw2_km_certified.py
python3 -I -B "$v"
python3 -I -O -B "$v"
python3 -I -B -W error "$v"
```

The two byte comparisons against the first stdout succeeded. Every stdout has 147 lines ending with `PASS: exact finite certificates for the qualified statements`. Hashes include the terminal newline. The hashes below were computed outside the verifier.

| Invocation | Exit | Stdout bytes | Stderr bytes | SHA256 of stdout |
|---|---:|---:|---:|---|
| `python3 -I -B` | 0 | 10070 | 0 | `d25b7eb607364a4e8cde9a25a3b6453f9d1b2a2533a5d5fdf59624589ad60e6f` |
| `python3 -I -O -B` | 0 | 10070 | 0 | `d25b7eb607364a4e8cde9a25a3b6453f9d1b2a2533a5d5fdf59624589ad60e6f` |
| `python3 -I -B -W error` | 0 | 10070 | 0 | `d25b7eb607364a4e8cde9a25a3b6453f9d1b2a2533a5d5fdf59624589ad60e6f` |

**SHA256 of each empty stderr**  
`e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855`

**SHA256 of the standalone verifier**  
`fd58f1f5b61c0e1259127b3e6b7951432a654ad0f549a353511a30e6008d117d`

