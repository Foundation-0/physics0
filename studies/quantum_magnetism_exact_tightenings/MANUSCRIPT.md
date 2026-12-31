# Exact energy bounds for three quantum spin systems

A repeating state of a few spins can give an energy bound on an infinite lattice. Here it gives a dimer instability threshold for Shastry-Sutherland and sharper upper bounds for cubic magnets. An independent series calculation encloses the conditional vortex-free energy at the honeycomb pure Kitaev point.

Throughout, $\mathbf S=\boldsymbol{\sigma}/2$, an undirected bond contributes once, and energy is divided by the number of spins. The exchange operator is

$$
\mathbf S_i\cdot\mathbf S_j=\tfrac12 P_{ij}-\tfrac14 I.
$$

Here $P_{ij}$ swaps the two spin states. The identity follows from the eigenvalues $+1,-1$ of the swap on the triplet and singlet, whose exchange eigenvalues are $1/4,-3/4$.

Take finite boxes that grow in all directions. Cutting them into compatible boxes of side $L$ removes $O(1/L)$ bonds per site, up to the fraction of sites in leftover strips. Each removed bond of coupling $J$ costs at most $3|J|/4$ in operator norm. The ground energy of the cut system is additive.

Taking the large-box limit at fixed $L$, then sending $L$ to infinity, makes the upper and lower limits agree.

Closing the boundary costs a vanishing energy per site by the same estimate.

## 1. Shastry-Sutherland dimer instability

### Hamiltonian and tile state

On $\mathbb Z^2$, use $H(g)=gX+D$. The sum $X$ contains the bonds from $(x,y)$ to $(x+1,y)$ and $(x,y+1)$ at every site. For each even-even lower-left corner add the dimer from $(x,y)$ to $(x+1,y+1)$ to $D$. For each odd-odd corner add the dimer from $(x+1,y)$ to $(x,y+1)$. These diagonals partition the sites into disjoint dimers.

Each square edge bounds one filled square. Its two triangles group the square edges incident on each of the two other corners $k$ into $g(\mathbf S_i+\mathbf S_j)\cdot\mathbf S_k$, with $i,j$ the diagonal. The singlet on $i,j$ is annihilated by $\mathbf S_i+\mathbf S_j$. The product of all diagonal singlets is therefore an eigenstate at every $g$ and has energy $(-3/4)/2=-3/8$ per site.

The $g=3/4$ witness uses $\{1,2,3,4\}\times\{0,1,2,3\}$ in lexicographic order. Translations by $4\mathbb Z^2$ partition the lattice. It has 24 internal square edges and four internal dimers. The other 16-spin witnesses use the same sites with different amplitudes.

The three four-spin witnesses use $(0,0),(1,1),(2,1),(1,2)$ in that order, translated by $2\mathbb Z^2$, with two internal bonds of each kind.

For $n$ sites let $z$ run over masks of weight $n/2$ in increasing integer order. Its bit at position $i$ specifies the spin at the $i$-th site. The JSON gives the first half of the real amplitudes $v_z$. Complete the list by reversing that half. Thus $v_z=v_{\bar z}$, where $\bar z=(2^n-1)\mathbin{\mathrm{xor}}z$. The squared norm is $B=\sum_z v_z^2$.

Fixed weight makes the one-site expectations of $S^x,S^y$ vanish because they change the weight. Complementation makes $\langle S^z\rangle=0$. In a tensor product of tiles every intertile bond expectation factors into one-site expectations and vanishes. On compatible tori large enough to keep the tiles distinct, the energy per site is

$$
E(g)=ag+b,\qquad
a=\frac{\sum_{ij\in X_{\rm in}}(2\sum_z v_zv_{P_{ij}z}-B)}{4nB},\qquad
b=\frac{\sum_{ij\in D_{\rm in}}(2\sum_z v_zv_{P_{ij}z}-B)}{4nB}.
$$

This gives a thermodynamic upper bound by the variational principle. The oracle sums unordered coordinate pairs and uses a different numerator. For each pair of masks exchanged by $P_{ij}$ with opposite spins at $i,j$, the loss from the overlap $B$ is $(v_z-v_{P_{ij}z})^2$. Each fixed mask has zero loss.

### First crossing of the supplied trial lines

The two calculations give the following slopes, intercepts and roots of $ag+b=-3/8$. The labels give the coupling at which each trial state was constructed.

| Coupling | $a$ | $b$ | Crossing if $a<0$ |
|---:|---:|---:|---:|
| $1/2$ | $0$ | $-3/8$ | |
| $27/40$ | $0$ | $-3/8$ | |
| $7/10$ | $0$ | $-3/8$ | |
| $3/4$ | $-7853080068371205/14343113088161848$ | $466194802121621/28686226176323696$ | $11223529618243007/15706160136742410$ |
| $39/50$ | $-7439478379059343/13501063260900584$ | $511347572823203/27002126521801168$ | $10637145018498641/14878956758118686$ |
| $4/5$ | $-450643903887578/814920693506547$ | $267122900066327/13038731096104752$ | $5156647061105609/7210302462201248$ |
| $17/20$ | $-964787138199399/1732365440929648$ | $287669355440357/12126558086507536$ | $4835128637880683/6753509967395793$ |
| $1$ | $-5938771435193655/10532775387034768$ | $316570527300897/10532775387034768$ | $284424086495929/395918095679577$ |

For each decreasing line, $b>-3/8$, so the unique positive root is $(-3/8-b)/a$. With positive denominators, comparing roots is a cross-multiplication of integers. Both programs check the five roots and find the unique minimum $g_*=11223529618243007/15706160136742410$.

For the winning line at any real $g$,

$$
E(g)+3/8=-\frac{7853080068371205}{14343113088161848}(g-g_*).
$$

It is zero at $g=g_*$ and strictly negative for every $g>g_*$. Consequently $e_0(g)\le E(g)<-3/8$ for all $g>g_*$. At $g_*$ this calculation ties the two trial energies. The threshold concerns the supplied states. An earlier trial gives a stronger instability endpoint at $697/1000$. [Dimer trial](https://doi.org/10.5281/zenodo.25643697).

### Nonsingular local certificate at $g=3/4$

The local lower certificate is a separate calculation at the coupling $3/4$. For a matching $p$ of one or two disjoint pairs let $P_p$ be the product of the swaps. The two operators are $A_a=\sum_p w_{a,p}P_p$ with integer coefficients. Expand each listed representative under the patch reflections, using the coefficient once per distinct image.

Put $f_1=241921$, $f_2=354636$, $d=10^7$ and $c=-5000000$.

The first patch contains $\{0,1,2,3\}^2$ with $(0,3),(3,0)$ removed. Its commuting reflections are $(x,y)\mapsto(y,x)$ and $(x,y)\mapsto(3-y,3-x)$. The second patch consists of $\{1,2,3,4\}\times\{0,1,2,3\}$ with four corners removed and has half-turn $(x,y)\mapsto(5-x,3-y)$.

Average each operator over cell shifts by $2\mathbb Z^2$ and the eight orientations generated modulo these shifts by $F(x,y)=(y,x)$ and $R(x,y)=(2-y,1+x)$. On a compatible torus the average gives equal coefficients to all images of a matching. This follows by reindexing the shifts and orientations. The average is identical for matchings in the same plane orbit.

The primary verifier sums the expanded coefficients by orbit and retains the pairing of sites in each key. The square edge orbit has total $3d/4$, the diagonal orbit has total $d/4$, and all other orbit totals are zero. In swap units these are the target weights because square edges have density two per site, dimers have density one half, and the swap coefficient of a bond of strength $J$ is $J/2$.

The scalar is $c/d=-g/2-1/8=-1/2$. The oracle compares the literal torus coefficients on sides six and eight, including both physical swap families and all vanishing terms.

Writing $\mathcal A$ for the average on a compatible torus and $N$ for its site count gives

$$
\frac{H(3/4)}N-\frac{c+f_1+f_2}{d}I
=\frac1d\sum_{a=1}^2\mathcal A(A_a-f_a I).
$$

The exact matrices prove that each $A_a-f_a I$ is positive definite. The resulting lower endpoint is $-4403443/10^7$. The orbit identity transfers the estimate to the thermodynamic limit.

Each $P_p$ commutes with common spin rotations. An eigenspace of the shifted operator therefore splits into spin multiplets. With an even number of spins each multiplet has an integer spin and contains weight zero. The squared norm at the next lower weight is $(s+m)(s-m+1)$ when the current weight is $m>-s$. Thus every eigenvalue occurs in the middle sector.

Within that sector the patch symmetries and bit complement are commuting involutions. For a sign character $\chi$, an orbit of masks contributes one vector if $\chi$ is trivial on the stabiliser. Its coefficients are $\chi(h)$ at $h z$, with each distinct mask included once. A nontrivial sign on the stabiliser forces the coefficient at $z$ to vanish.

The projections $|G|^{-1}\sum_h\chi(h)h$ sum to the identity, since the sum of character values at a nonidentity element is zero. Different characters are orthogonal.

For two such vectors the matrix entry is the signed action on the first representative multiplied by the size of its orbit. Because the operator commutes with the group, each mask in the orbit contributes the same value after accounting for its sign. These are congruence forms in an unnormalised basis. Their dimensions are $460,408,418,430,428,440,450,398$ and $252,210,220,242$, summing to $3432$ and $924$.

For each integer Gram matrix $M$ of order $n$, let $K=2^{b+2\ell+12}$ with $b$ the largest diagonal bit length and $\ell$ the bit length of $n$. Form an integer lower triangular matrix $C$ one row at a time. For $i>j$, round $(KM_{ij}-\sum_{k<j}C_{ik}C_{jk})/C_{jj}$ to the nearest integer, with ties upward.

At $i=j$, take the integer square root of $KM_{ii}-\sum_{k<i}C_{ik}^2-K/4$ rounded down.

The verifier checks positive pivots and all rows of $R=KM-CC^{\mathsf T}$. Each absolute off-diagonal residual counts against both incident rows. Every $R_{ii}-\sum_{j\ne i}|R_{ij}|$ is strictly positive.

The inequality $2|u_i u_j|\le u_i^2+u_j^2$ then bounds $u^{\mathsf T}Ru$ below by the sum of those positive margins times $u_i^2$. This proves $KM=CC^{\mathsf T}+R\succ0$. The matrix digests also match the stored blocks.

The oracle proves the same 12 blocks by rounded Schur complements. Start with $2^{32}M$. At a positive pivot $p$, write $v$ for the column below it and $r$ for its length. Choose $L$ as a power of two strictly larger than $4\max_i |v_i|$. Approximate $v_i/p$ by $\lfloor Lv_i/p\rfloor/L$, multiply by $v_j$, and round to the nearest integer.

The ratio approximation adds less than $1/4$ of error after multiplication. The final rounding adds at most $1/2$. The oracle computes one triangle and reflects it. Subtract this approximate rank-one matrix from the active block and shift its diagonal down by $r$. The exact Schur complement dominates the rounded, shifted matrix because the absolute errors in any row sum to less than $r$.

The last positive pivot gives a positive definite matrix of order one. At each earlier step the positive pivot and positive definite Schur complement give a positive definite matrix by completing the square.

## 2. Optimised dimers on three-dimensional lattices

### Dimer geometry and finite spin calculation

On simple cubic, use $\mathbb Z^3$ with exchange one at squared distance one and exchange $j$ on the face diagonals at squared distance two. Face-centred cubic, or FCC, uses the sites in $\mathbb Z^3$ with even coordinate sum and exchange one at squared distance two.

Simple-cubic partners toggle the low bit of the first coordinate. FCC partners toggle the low bits of the first two coordinates. These maps are involutions and select one nearest-neighbour bond per spin.

Use signs $\sigma_i=(-1)^{x+y+z}$ for Néel order, $(-1)^{x+y}$ for stripe order on simple cubic, and $(-1)^x$ for type I on FCC. The endpoints of each dimer have opposite signs. Order each dimer with the positive site first and give it the state

$$
|\psi(t)\rangle=\frac{|\uparrow\downarrow\rangle-t|\downarrow\uparrow\rangle}{\sqrt{1+t^2}},
\qquad 0\le t\le1.
$$

On the antiparallel basis $4\mathbf S_i\cdot\mathbf S_j$ has diagonal entries $-1$ and off-diagonal entries $2$. Its expectation divided by four is $-1/4-t/(1+t^2)$. The transverse moments of either site vanish and $\langle S_i^z\rangle=\sigma_i(1-t^2)/(2(1+t^2))$.

Across two dimers use the tensor product of the two states, allowing both relative sign orientations. The $X_i X_j$ and $Y_i Y_j$ products flip one bit in each dimer and reach basis states outside the two antiparallel subspaces. Only $Z_i Z_j$ contributes on these cross bonds. The cross-bond expectation is $\sigma_i\sigma_j(1-t^2)^2/[4(1+t^2)^2]$.

The primary evaluates Pauli expectations on a four-spin cluster with both orientations at $t=0,1/5,2/3,1$. The oracle builds the tensor product in all 16 basis slots and checks all six exchanges from the swap identity. On an even torus the matching and signs close periodically. The product expectation counts each bond once. Taking even tori of growing side transfers the finite variational estimate to the lattice.

### Minimisation and realisability

Let $A=N^{-1}\sum_{ij\ {\rm off\ matching}}J_{ij}\sigma_i\sigma_j$. For Néel order the six axial neighbours carry negative products, twelve face diagonals carry positive products, and the removed dimer has a negative product. Halving the directed counts gives $A=-5/2+6j$.

For stripe order the axial signed sum is $-2$ and the face-diagonal signed sum is $-4$, before removing one negative axial bond. Thus $A=-1/2-2j$. FCC type I has eight negative and four positive bonds per site before removing one negative bond, giving $A=-3/2$.

For $x=2t/(1+t^2)$, the square of $2|\langle S_i^z\rangle|$ is $1-x^2$. The internal dimer energy is $-1/4-x/2$ with one dimer per two sites. Thus

$$
U(x)=-\frac{1+2x}{8}+\frac{A(1-x^2)}4,\qquad
x_*=-\frac1{2A}.
$$

Here every relevant $A\le-1/2$, giving $0<x_*\le1$ and the exact rational radicand $r=1-x_*^2\ge0$. Write $y=\sqrt r$ and $t=x_* /(1+y)$. Since $0\le y<1$, the ratio $t$ lies in $(0,1]$. The identity $x_*^2+y^2=1$ gives $(1+y)^2+x_*^2=2(1+y)$, so $2t/(1+t^2)=x_*$.

Completing the square gives

$$
U(x)=\frac{4A^2-2A+1}{16A}-\frac A4(x-x_*)^2,\qquad
U(x_*)=\frac A4-\frac18+\frac1{16A}.
$$

Because $-A/4>0$, the unique minimum on $[0,1]$ is the stated stationary point. Its energy is rational because the energy uses only $x_*$ and $1-x_*^2$. The programs check the radicands as fractions. In lowest terms $r$ has rational square root exactly when its numerator and denominator are both perfect squares. This follows from unique prime factorisation.

| Lattice and coupling | Order | $A$ | $x_*$ | $r=1-x_*^2$ |
|---|---|---:|---:|---:|
| Simple cubic $j=0$ | Néel | $-5/2$ | $1/5$ | $24/25$ |
| Simple cubic $j=1/5$ | Néel | $-13/10$ | $5/13$ | $144/169$ |
| Simple cubic $j=1/4$ | Néel | $-1$ | $1/2$ | $3/4$ |
| Simple cubic $j=3/10$ | stripe | $-11/10$ | $5/11$ | $96/121$ |
| Simple cubic $j=1/2$ | stripe | $-3/2$ | $1/3$ | $8/9$ |
| FCC | type I | $-3/2$ | $1/3$ | $8/9$ |

The only rational optimising ratio in the table is $t=1/5$ at $j=1/5$. If $t$ is rational then $y=(1-t^2)/(1+t^2)$ is rational. The other radicands therefore imply irrational $t$.

### Previous upper bounds

The motifs label the trial states. States at the same physical coupling use the same dimer amplitudes. The improvement per site is $U(x_{\rm old})-U(x_*)=(-A/4)(x_{\rm old}-x_*)^2$. The oracle also computes both endpoints by summing the individual bond energies on a side-four torus.

| Lattice and coupling | Motif | Old $t$ | Previous upper | Optimised upper | Improvement |
|---|---|---:|---:|---:|---:|
| Simple cubic $0$ | star | $1/10$ | $-31623/40804$ | $-31/40$ | $1/408040$ |
| Simple cubic $1/4$ | square | $1/4$ | $-1011/2312$ | $-7/16$ | $1/4624$ |
| Simple cubic $1/4$ | cube | $1/4$ | $-1011/2312$ | $-7/16$ | $1/4624$ |
| Simple cubic $1/4$ | twin stars | $1/4$ | $-1011/2312$ | $-7/16$ | $1/4624$ |
| Simple cubic $3/10$ | twin stars | $1/5$ | $-3079/6760$ | $-201/440$ | $5/3718$ |
| Simple cubic $1/2$ | twin stars | $1/6$ | $-1483/2738$ | $-13/24$ | $1/32856$ |
| FCC | tetrahedron | $1/6$ | $-1483/2738$ | $-13/24$ | $1/32856$ |
| FCC | octahedron | $1/6$ | $-1483/2738$ | $-13/24$ | $1/32856$ |
| FCC | pyramid | $1/6$ | $-1483/2738$ | $-13/24$ | $1/32856$ |
| FCC | first shell | $1/6$ | $-1483/2738$ | $-13/24$ | $1/32856$ |
| Simple cubic $1/5$ | twin stars | $1/5$ | $-259/520$ | $-259/520$ | $0$ |

## 3. Pure Kitaev energy from the vortex-free representation

### Formula and reduction to positive moments

Use the pure Hamiltonian $K\sum_{\langle ij\rangle_\gamma}S_i^\gamma S_j^\gamma$ with $|K|=1$ and the three bond directions labelled by $\gamma$. The calculation is conditional on the vortex-free thermodynamic energy representation.

In the Pauli convention used by Kitaev the coupling is $J_\gamma^{\rm Kit}=-K/4$. [Kitaev, Anyons in an exactly solved model and beyond](https://arxiv.org/abs/cond-mat/0506438).

In that representation the positive band is $2|J_\gamma^{\rm Kit}||1+e^{iu}+e^{iv}|$. The two-site cell has one positive mode at each momentum and contributes minus half its energy in the vacuum. Dividing by two sites gives the same integral for either sign of $K$,

$$
e_{\rm vf}=-\frac1{8(2\pi)^2}\int_0^{2\pi}\int_0^{2\pi}|1+e^{iu}+e^{iv}|\,du\,dv .
$$

Condition on $|1+e^{iu}|=r$. With $u$ uniform, $r=2\cos t$ for $t\in[0,\pi/2]$ with density $2/\pi$. Shifting the second uniform phase reduces its average to $\max(1,r)$ times the phase average of $|1+s e^{iv}|$, with $s=\min(r,1/r)$ and $s=0$ at $r=0$. For $s<1$, multiply the conjugate binomial series of exponent $1/2$ and average in $v$.

Only equal powers survive, giving $\sum_{n\ge0}c_ns^{2n}$, where $c_n=\binom{1/2}{n}^2$. The phase integrand converges uniformly as $s\uparrow1$, since the absolute values differ by at most $1-s$. The coefficient bound below makes the series converge there as well. Split the $t$ integral at $r=1$ to obtain

$$
e_{\rm vf}=-\frac1{4\pi}\sum_{n\ge0}c_n(M_n+N_n),
\qquad
M_n=\int_{\pi/3}^{\pi/2}r^{2n}\,dt,\qquad
N_n=\int_0^{\pi/3}r^{1-2n}\,dt.
$$

Here $c_0=1$, $c_n/c_{n-1}=(2n-3)^2/(4n^2)$, $M_0=\pi/6$ and $N_0=\sqrt3$. Integrating the derivative of $2^{2n-2}\sin t\cos^{2n-1}t$ on the interval for $M_n$ gives a boundary difference $-\sqrt3/4$ and the recurrence

$$
M_{n-1}=\frac{2nM_n+\sqrt3}{8n-4}\quad(n\ge1).
$$

For $N_n$, the derivative of $2^{1-2n}\sin t\cos^{2-2n}t$ gives boundary difference $\sqrt3/4$. Its two terms are $(2n-2)r^{1-2n}$ and $-(2n-3)r^{3-2n}/4$, so

$$
N_n=\frac{\sqrt3+(2n-3)N_{n-1}}{8n-8}\quad(n\ge2),\qquad
N_1=\tfrac12\log(2+\sqrt3)
=\sqrt3\sum_{k\ge0}\frac{1}{(2k+1)3^{k+1}} .
$$

The seed follows by integrating $\sec t/2$ and expanding $\operatorname{atanh}(1/\sqrt3)$.

### Tail and integer enclosure

For $n\ge1$, $c_n\le1/(4n^3)$. This holds at $n=1$, and $4(n-1)^3-n(2n-3)^2=3n-4>0$ proves the induction for $n\ge2$. On the interval for $M_n$, the log derivative of $r$ is $-\tan t\le-\sqrt3$. Integrating the exponential bound from $r(\pi/3)=1$ gives $0\le M_n\le1/(2n\sqrt3)\le1/(2n)$.

For the first part of $N_n$, up to $\pi/4$, $r\ge\sqrt2$ and the interval length is less than one. Its contribution is at most $2^{1-n}\le1/n$. On the remaining part, $\tan t\ge1$ gives $r(t)\ge\exp(\pi/3-t)$, so the contribution is at most $1/(2n-1)\le1/n$. Thus $M_n+N_n\le5/(2n)\le3/n$. The positive tail after $m$ is at most

$$
\frac34\sum_{n>m}n^{-4}\le\frac34\int_m^\infty u^{-4}\,du=\frac1{4m^3}.
$$

The oracle uses $5/(24m^3)$ from the stronger coefficient $5/(2n)$. These arguments apply at the band zeros.

The primary accumulates $N_0$ and substitutes out the $M$ moments one at a time. Start with $b_0=1$ multiplying $M_0$. At step $j$ add $b_{j-1}\sqrt3/(8j-4)+c_jN_j$ and set $b_j=c_j+2jb_{j-1}/(8j-4)$. After $m=400000$ steps, the finite sum differs from the accumulated sum by $b_mM_m$, between zero and $b_m/(2m)$. The positive remainder after $m$ terms is then added to the upper endpoint.

All recurrences use nonnegative factors. For scale $S=10^{36}$, represent each bound by an integer in units of $1/S$. Each division uses a floor on the lower path and a ceiling on the upper path. For integers $a\ge0$, $b>0$, these bound $a/b$ and introduce less than one scaled unit of new error.

With nonnegative operands, endpoint order is preserved under addition, multiplication and division by a positive integer. Induction encloses the accumulated sum including all propagated errors.

The integer root of $3S^2$ and its successor enclose $\sqrt3$ in the same units. The seed keeps 85 terms and bounds the rest by $\sqrt3/(2\cdot3^{85})$, from the geometric series.

The two arctangent series in Machin's formula $\pi=16\arctan(1/5)-4\arctan(1/239)$ keep 40 terms each. The first omitted positive term bounds each error. The formula follows from the tangent addition law and the range of the angles.

The oracle bounds $\pi$ using $4(\arctan(1/2)+\arctan(1/3))$ and uses scale $10^{54}$. It accumulates the $N$ series on an ascending sweep. Starting from $0\le M_m\le1/(2m)$, it then accumulates the $M$ series in descending order, recovering $c_{j-1}$ by inverting the exact ratio and inserting $M_0=\pi/6$. Both sweeps use only a fixed number of stored integers.

If $0<T_l\le\sum c_n(M_n+N_n)\le T_u$ and $0<\pi_l\le\pi\le\pi_u$, the energy is in $[-T_u/(4\pi_l),-T_l/(4\pi_u)]$. Both verifiers compare these rational quotients to the signed grid endpoints and give

$$
\boxed{\displaystyle
e_{\rm vf}\in
\left[\frac{-196824654693986708}{10^{18}},
      \frac{-196824654693986707}{10^{18}}\right].}
$$

An upper energy printed to a fixed number of places must be rounded towards positive infinity to preserve the inequality. For example, both programs use the fraction $-2066127693271926161/4829407549405484400$ only as a rounding test case. Its nearest nine-place value is $-0.427822186$, below the fraction. Its upward nine-place value is $-0.427822185$.
