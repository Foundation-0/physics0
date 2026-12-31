# A sharp trace bound for the octonionic Glennie mixing slot

The degree-nine trace associated with this slot has eight monomials in fourteen variables. Its sharp absolute bound on the product of three unit spheres is $4/27$. The degree-eight Glennie matrix has zero diagonal, and a specified pair of its entries recovers the trace invariant.

## Scope and references

The degree-eight identity $G_8$ separating special from exceptional Jordan algebras is due to C. M. Glennie, "Identities for special Jordan algebras", Journal of Algebra 4 (1966). The Albert algebra $H_3(\mathbb{O})$ and the adjugate and quadratic representation formalism are standard prior work.

The Moufang identities and the cubic norm formulas are also standard; see McCrimmon, "A Taste of Jordan Algebras", and Springer and Veldkamp, "Octonions, Jordan Algebras and Exceptional Groups". This bundle uses the convention $\{X,Y\}=2X\circ Y$.

The scope of this bundle is exact symbolic verification, and nothing beyond it: the fourteen-variable mixing-slot polynomial $Q$ and the sharp bound $|Q|\le 4/27$ for this family via a sum of squares with two cubic deficits. Exact equality witnesses live in $\mathbb{Q}(\sqrt2,\sqrt3)$, with rational witnesses on and off the slice.

The constant $4/27$ is sharp for this family only; no claim is made about general unit triples in $J_3(\mathbb{O})$.

## Octonions and the Albert product

Let $e_0=1$, and let $e_i^2=-1$ for $1\le i\le7$. The oriented triples are $123,145,246,347,176,257,365$. For a triple $ijk$, set $e_i e_j=e_k$ and use its cyclic rotations. Reversing a pair changes the sign. Extend by bilinearity.

Conjugation fixes $1$ and negates every $e_i$ for $i>0$. The doubling convention is

$$
 (p,q)(r,s)=(pr-\bar s q,\;sp+q\bar r),\qquad
 \overline{(p,q)}=(\bar p,-q).
$$

Starting with the reals, append the new basis units after the previous set at each doubling. The oracle checks each of the 64 signed products against the oriented cycles.

The unit, conjugation identities, and $x\bar x=N(x)1$, with $N(x)=\sum_i x_i^2$, follow by checking basis vectors and polarising the quadratic identity. Every nonzero real octonion has two-sided inverse $\bar x/N(x)$. Nonassociativity follows from $(e_1e_2)e_4=e_7$ and $e_1(e_2e_4)=-e_7$.

For alternativity the verifier checks both linearisations in the repeated argument of $(xx)y=x(xy)$ and $(yx)x=y(xx)$. For the norm identity it checks the following on basis elements.

$$
 \langle xy,vw\rangle+\langle xw,vy\rangle
 =2\langle x,v\rangle\langle y,w\rangle .
$$

Here $\langle\cdot,\cdot\rangle$ is the real coordinate dot product. By multilinearity the equation holds for all arguments, so $v=x$ and $w=y$ give $N(xy)=N(x)N(y)$. The same basis check in the repeated argument proves the three Moufang identities.

$$
\begin{aligned}
 (xy)(zx)&=(x(yz))x,\\
 x(y(xz))&=((xy)x)z,\\
 ((zx)y)x&=z(x(yx)).
\end{aligned}
$$

The oracle repeats these checks by expanding the identities on generic octonions from the doubling table.

Write $F_{ij}(v)$ for the matrix with $v$ in entry $ij$, $\bar v$ in entry $ji$, and zero elsewhere. Define $J(X,Y)=X\circ Y=(XY+YX)/2$, where each matrix product is a sum of binary octonion products. The three diagonal units and $F_{12}(e_i),F_{23}(e_i),F_{31}(e_i)$ form a basis of dimension 27.

The verifier checks Hermitian closure, commutativity, the identity matrix, and the trace form on the basis. In these coordinates $\operatorname{Tr}(X^2)$ is the sum of the three diagonal squares plus twice the sum of the off-diagonal coordinate squares. Thus a sum of Jordan squares vanishes over the reals only when every matrix being squared is zero.

With $L_XY=X\circ Y$, the Jordan identity is $[L_{X^2},L_X]=0$. Its full polarisation is

$$
 [L_{X\circ Y},L_Z]+[L_{Y\circ Z},L_X]+[L_{Z\circ X},L_Y]=0 .
$$

The verifier checks this operator on the whole basis for all $\binom{29}{3}=3654$ unordered triples with repetition. Taking $X=Y=Z$ recovers $[L_{X^2},L_X]=0$ for arbitrary $X$. It also checks both orders of the concrete pair $X=2E_{11}+3F_{12}(e_2)-F_{31}(1)$ and $Y=E_{33}-2F_{12}(e_7)+4F_{31}(e_5)$.

## The two matrix polynomials and the trace

In one-based matrix indices set

$$
\begin{aligned}
 A&=F_{12}(ae_1)+F_{23}(b), & B&=F_{12}(ce_2)+F_{31}(d),\\
 C&=F_{23}(H)+F_{31}(ee_2)+F_{12}(f), & H&=\sum_{m=0}^7 h_m e_m .
\end{aligned}
$$

Here $e$ without a subscript is a scalar slot. This fourteen-parameter family $(A,B,C)$ is the mixing slot of the title. Let $D=A\circ B$ and define the quadratic representation $U$ and its polarisation $T$ by

$$
\begin{aligned}
 U_XY&=2X\circ(X\circ Y)-X^2\circ Y,\\
 T(X,Y,Z)&=2\big((X\circ Y)\circ Z+(Z\circ Y)\circ X-(X\circ Z)\circ Y\big).
\end{aligned}
$$

The factor 2 in $G_8$ follows the convention $\{X,Y\}=2X\circ Y$ stated above.

$$
\begin{aligned}
 H_8(A,B,C)&=T(U_AU_B C,C,D)-U_AU_B U_C D,\\
 G_8(A,B,C)&=2\big(H_8(A,B,C)-H_8(B,A,C)\big),\\
 R&=C\circ\big(U_B U_A U_C D-U_A U_B U_C D\big),\\
 Q&=\operatorname{Tr} R=\sum_{i=1}^3 R_{ii}.
\end{aligned}
$$

The trace sums the real diagonal entries, with $\operatorname{Tr} I=3$. The signs in $R$ fix the sign of the invariant.

Write $H=P+V$, with $P=\sum_{m=0}^3 h_m e_m$ and $V=\sum_{m=4}^7h_m e_m$. Put $z=N(V)$, $L=de+cf$, and $P'=P-2h_2e_2$. The degree-eight matrix has zero diagonal. Its upper entries are given below, and the lower entries are their conjugates.

$$
\begin{aligned}
 (G_8)_{12}&=2acd\big[abc(z+PV)+(b^2 L-a^2de)e_1V\big],\\
 (G_8)_{13}&=2ac\big[abd^2(e_2(P'V)-ze_2)+(a^2d^2f-b^2cL)e_3V\big],\\
 (G_8)_{23}&=4a^2bcdL V .
\end{aligned}
$$

In particular $\operatorname{Tr} G_8=0$. Write $[e_2]x$ for the $e_2$ coordinate. The two equivalent projections are

$$
 Q=f\operatorname{Re}(G_8)_{12}-e[e_2](G_8)_{13}
   =\tfrac16\operatorname{Tr}(C\circ G_8).
$$

The degree-nine matrix $R$ has nonzero polynomials in all three real diagonal coordinates and all eight coordinates of every off-diagonal entry. Its diagonal entries sum to

$$
 \boxed{Q=2a^2bcd(de+cf)(h_4^2+h_5^2+h_6^2+h_7^2).}
$$

### Exact coefficient proof

Each term has a matrix index, a basis unit index, a sorted list of variable indices, and a rational coefficient. For each product of terms in $X_{ij}$ and $Y_{jl}$, concatenate and sort the variable lists and multiply the basis units using the signed table. Accumulate the result in entry $il$. Repeat with the matrices exchanged and divide the sum by two to obtain $J$.

Starting from the three linear matrices above, apply that recurrence to $U,T,H_8,G_8,R$. Summing the diagonal coefficients of $R$ gives coefficient $2$ at the following sorted lists for each $m=10,11,12,13$.

$$
 (0,0,1,2,3,3,4,m,m),\qquad(0,0,1,2,2,3,5,m,m).
$$

The variable order is $a,b,c,d,e,f,h_0,\ldots,h_7$. Every other coefficient is zero, including each with any of $h_0,\ldots,h_3$. In particular $H\in\operatorname{span}\{1,e_1,e_2,e_3\}$ implies $Q=0$ and $G_8=0$. This vanishing also follows classically, because $H_3(\mathbb{H})$ is special and Glennie's polynomial vanishes on special Jordan algebras.

The table gives 144 terms across the entries of $G_8$ and 920 across those of $R$, counting both triangles. Each is stored under its zero-based row, column, and octonion basis index. Both verifiers regenerate the entire table and check the projections before reading the certificate. [Coefficient table](CERTIFICATES.json)

### Independent expansion

The oracle uses diagonal scalars $d_i$ and cyclic off-diagonal entries $x_i$ in positions $12,23,31$. For a second matrix with scalars $g_i$ and entries $y_i$, the doubled Jordan product has cyclic edge $i$

$$
 (d_i+d_j)y_i+(g_i+g_j)x_i+\overline{x_j y_k+y_j x_k}
$$

and diagonal $i$ equal to $2(d_i g_i+\langle x_i,y_i\rangle+\langle x_k,y_k\rangle)$, with $i,j,k$ cyclic. These formulas follow by multiplying along the three possible intermediate matrix indices.

Let $\langle X,Y\rangle_J=\operatorname{Tr}(X\circ Y)$, $\sigma(X)=((\operatorname{Tr}X)^2-\operatorname{Tr}(X^2))/2$, and $X^\#=X^2-(\operatorname{Tr}X)X+\sigma(X)I$. Write $X\times Y=(X+Y)^\#-X^\#-Y^\#$.

The oracle verifies $X\circ X^\#=N_J(X)I$ and $dN_J(X)[Y]=\langle X^\#,Y\rangle_J$ by expanding in all 27 coordinates. It takes $N_J(X)$ as the common diagonal in the first relation.

Differentiate the first relation and substitute the expression for $X^\#$. This yields $U_XY=\langle X,Y\rangle_J X-X^\#\times Y$. Polarisation of $U_XY$ in $X$ gives $T$. The oracle uses these adjugate formulas and packs monomial exponents as base-32 digits to perform a second full expansion.

## Sharp bound from two cubic deficits

Assume $a^2+b^2=c^2+d^2=N(H)+e^2+f^2=1$. Use

$$
 x=b^2,\quad t=e^2+f^2,\quad s=c^2+d^2,\quad n=N(H),\quad
 u=4c^2d^2,\quad \ell=L^2 .
$$

The balance, alignment, and quaternionic norm deficits obey

$$
 s^2-u=(c^2-d^2)^2,\qquad st-\ell=(ce-df)^2,\qquad
 n-z=\sum_{m=0}^3h_m^2.
$$

For either $v=x$ or $v=t$, write $K=4/27$ and use

$$
 \Delta(v)=K-v(1-v)^2=(v-\tfrac13)^2(\tfrac43-v).
$$

The last factor is at least $1/3$ because $v\in[0,1]$. The two substitutions give $a^4b^2\le K$ and $t(1-t)^2\le K$, respectively.

Let $p=x(1-x)^2$ and $r=t(1-t)^2$. On the slice the exact squared gap is

$$
\begin{aligned}
 K^2-Q^2={}&K\Delta(x)+p\Delta(t)+pr(c^2-d^2)^2\\
 &+pu(1-t)^2(ce-df)^2
   +pu\ell(1-t+z)\sum_{m=0}^3h_m^2 .
\end{aligned}
$$

Each summand is nonnegative on the slice. The five summands are successive differences along the sequence

$$
 K^2,\quad Kp,\quad pr,\quad pru,\quad pu\ell(1-t)^2,\quad pu\ell z^2=Q^2 .
$$

For an identity in the unrestricted polynomial ring, add the three terms below to the right-hand side. Each vanishes on the slice. Both verifiers expand this identity in all fourteen variables.

Both verifiers also check the exact decompositions that write each deficit factor as a sum of squares with positive coefficients plus a slice equation times a polynomial, so nonnegativity on the slice reduces to those verified identities. The final step from sums of squares to nonnegativity over the reals, and the necessity chain in the next section, are argued here in prose.

$$
\begin{aligned}
 &(1-a^2-x)x(1-x+a^2)u\ell z^2,\\
 &(1-s)p\big(r(1+s)+u(1-t)^2 t\big),\\
 &(1-t-n)pu\ell(1-t+z).
\end{aligned}
$$

## Equality on the slice

The first summand forces $x=1/3$ and gives $p=K>0$. The second forces $t=1/3$, so $r=K>0$. The third forces $c^2=d^2=1/2$ and $u=1$. The fourth forces $ce=df$ and $\ell=t>0$. In the fifth summand, $1-t+z>0$, so every quaternionic coordinate of $H$ vanishes.

The full equality conditions are

$$
\begin{gathered}
 b^2=\tfrac13,\quad a^2=\tfrac23,\quad c^2=d^2=\tfrac12,\quad
 e^2=f^2=\tfrac16,\quad ce=df,\\
 h_0=h_1=h_2=h_3=0,\qquad
 h_4^2+h_5^2+h_6^2+h_7^2=\tfrac23 .
\end{gathered}
$$

The values of $e^2,f^2$ follow because $(e,f)$ is proportional to $(d,c)$ and has squared length $1/3$. Conversely all five terms vanish under these conditions. The sign of $Q$ is the sign of $bcd(de+cf)$.

For either sign choose

$$
 a=\frac{\sqrt6}{3},\quad b=\pm\frac{\sqrt3}{3},\quad
 c=d=\frac{\sqrt2}{2},\quad e=f=\frac{\sqrt6}{6},\quad H=\frac{\sqrt6}{3}v .
$$

The vector $v$ can be any unit vector on the transverse $S^3$. Rotating $v$ preserves $z$ and therefore $Q$. Both engines directly evaluate the matrix expressions for both signs at $v=e_4$, $v=-e_5$, and $v=(e_4-e_5+e_6+e_7)/2$ in $\mathbb{Q}(\sqrt2,\sqrt3)$. Coefficients are stored in the basis order $1,\sqrt2,\sqrt3,\sqrt6$.

The rational slice checks use the following Pythagorean coordinates. Each point is evaluated directly in the Albert algebra.

| $(a,b)$ | $(c,d)$ | $(e,f)$ | $H$ | $Q$ |
| --- | --- | --- | --- | --- |
| $(3,4)/5$ | $(4,3)/5$ | $(12,16)/25$ | $3e_4/5$ | $31104/390625$ |
| $(5,-12)/13$ | $(8,15)/17$ | $(3,4)/13$ | $(36+48e_5)/65$ | $-510935040/23714112617$ |
| $(3,4)/5$ | $(5,12)/13$ | $(12,16)/25$ | $3e_1/5$ | $0$ |

The independent oracle compares both matrices from direct rational arithmetic with their expanded polynomials at 27 points off the slice. The points come from a three-parameter grid with rational nodes $-2/3,1/4,3/5$. Full coefficient coverage comes from the independent expansions.
