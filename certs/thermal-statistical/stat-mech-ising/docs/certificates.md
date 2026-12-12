# How to read the certificates

Each line is ASCII with one space between fields and a final LF. A vector is a
comma-separated list. Coefficients start at degree zero and include zero terms.
Rationals have a positive denominator, are reduced, and omit a denominator of one.
The suite order is fixed. Both verifiers compute each field from the graph or
protocol definition in their own source. Neither verifier uses dimensions, counts
or coefficients from the input to direct the calculation. This also bounds reads
on malformed inputs.

Python uses integers and `Fraction`. C uses checked signed 128-bit arithmetic for
counts, algebra and rational operations. It cancels factors before multiplication
and rejects an unrepresentable intermediate, including a positive magnitude that
cannot fit. Small bounded indices and bit masks use native integers. SHA-256 uses
unsigned modular word arithmetic.

## Spin sums and transfer matrices

```text
TM L row_major_exponents
CHAIN plus minus squared_difference plus_power_16 minus_power_16
RING N Z C_1 ... C_(N-1)
TORUS L M Z
```

Let $m$ count bonds, $E$ count agreeing bonds, and $d=m-E$ count disagreements.
Then the physical energy is $H=-Jm+2Jd$. Removing the common factor $e^{Km}$
from the partition function gives $Z(x)=\sum_\sigma x^{d(\sigma)}$ with
$K=\beta J$ and $x=e^{-2K}$. Thus $E_{\max}-E$ is the cut size when $E$ is the
agreement score. Every coefficient is a nonnegative integer. Summing them gives
$2^N$, and the constant term counts the two uniform ground states.

Rows $a,b$ are binary words of length $L$. Each entry of the transfer matrix is

$$
T_{ab}=x^{h(a)+d_H(a,b)},
$$

where $h$ counts horizontal disagreements on the cyclic row and $d_H$ is
Hamming distance. The trace of $T^M$ closes the vertical direction. Expanding
that trace visits each ordered list of $M$ rows exactly once. A side of length
two has two parallel bonds per cyclic pair. At width one the horizontal cost
vanishes and the vertical bonds form the ring. The verifiers compare every
coefficient with direct enumeration of 131,064 ring and 70,480 torus assignments.

For width one the vectors $(1,1)$ and $(1,-1)$ have eigenvalues
$\lambda_+=1+x$ and $\lambda_-=1-x$. The chain checks the two modes through
distance 16. The field `squared_difference` records
$\lambda_+^2-\lambda_-^2=4x$. For every $x>0$, this gives a strict gap
$\lambda_+-|\lambda_-|=2\min(x,1)>0$. The infinite-chain growth rate is
$\lim_{N\to\infty} Z_{C_N}^{1/N}=1+x$ by the trace formula. Its logarithm is
analytic at each finite real $K$, ruling out a zero-field finite-temperature
free-energy singularity in one dimension.

The mode ratio $t=\lambda_-/\lambda_+=\tanh K$ gives the endpoint correlation
$t^r$ on an open chain and at fixed distance on the infinite chain. A finite
ring has a second path around the seam. Each `RING` record checks

$$
Z_{C_N}=\lambda_+^N+\lambda_-^N,\qquad
C_r=\sum_\sigma \sigma_0\sigma_r x^{d(\sigma)}
=\lambda_+^{N-r}\lambda_-^r+\lambda_-^{N-r}\lambda_+^r .
$$

The normalized ring correlation is $(t^r+t^{N-r})/(1+t^N)$. The suite checks
119 signed numerator polynomials, one for every $1\le r<N$ in the 14 rings.

## Even subgraphs and Kramers–Wannier duality

```text
KW graph n m faces even cuts walls_00 [walls_10 walls_01 walls_11]
KW fixed root inverse determinant matrix_square
```

Write $C_G(u)$ for the unnormalized cut sum over the $2^n$ spin assignments,
and $E_k$ for the number of $k$-edge subsets with even degree at each vertex.
A bond with weight one on agreement and $u$ on disagreement has weight
$[(1+u)+(1-u)\sigma_i\sigma_j]/2$. In the product expansion every odd spin
power sums to zero. The surviving subsets give the cleared identity

$$
2^n\sum_{k=0}^{m} E_k(1-u)^k(1+u)^{m-k}=2^m C_G(u).
$$

In particular, at $u=1$ both sides are $2^{n+m}$. The multiplier of $C_G$
after dividing by $2^n$ must be $2^{m-n}$. The factor of two from flipping
all dual spins enters a separate count of walls.

The paired edge lists identify a primal bond with the dual bond crossing it.
The planar cases are cube to octahedron, octahedron to cube, tetrahedron to
itself and the four-rim wheel with a central hub to itself. A dual spin
configuration marks the primal bonds crossing its cut. For the square tori
of sides two and three, also toggle a horizontal winding cycle, a vertical
one, or both. The four resulting sectors are the four choices of boundary
twist. The graph is self-dual, but the untwisted spin sum alone misses
winding classes. For example, on the side-two torus there are four even
subsets of size two and no untwisted walls of that size.

The verifiers compare labelled masks for all 270,912 primal subsets across
the six cases. Each of the 1,240 even masks occurs twice in the combined
dual spin lists. Every other mask has multiplicity zero. Thus the sum of the
recorded wall polynomials is $2\sum_k E_k u^k$. Each connected graph also
has exactly $2^{m-n+1}$ even subsets.

For $f(u)=(1-u)/(1+u)$, the matrix
$A=\left(\begin{smallmatrix}-1&1\\1&1\end{smallmatrix}\right)$ has determinant
$-2$ and $A^2=2I$. The denominators are positive on $[0,1]$, the endpoints
exchange, and

$$
f(a)-f(b)=\frac{-2(a-b)}{(1+a)(1+b)}.
$$

Hence $f$ is a decreasing involution. Pairs $(a,b)$ encode $a+b\sqrt{2}$.
The verifiers check $u_c=(-1,1)$ lies in $(0,1)$, satisfies
$u_c^2+2u_c-1=0$ and is fixed by $f$. Its inverse $(1,1)$ gives
$(u_c^{-1}-u_c)/2=\sinh(2K_c)=1$. The two open intervals on opposite
sides of $u_c$ therefore map bijectively onto one another. This establishes
the algebraic self-dual condition for the Onsager point. Identifying a phase
transition in the infinite square lattice requires a separate argument.

## Random clusters and colorings

```text
FK graph n m q2 q3 q4 proper_counts
```

For each $q$ in $\{2,3,4\}$, count a coloring with $k$ monochromatic edges
by its polynomial $(1+v)^k$. Expanding the product first over the selected
edges $A$ forces a common color on every connected component, including
isolated vertices. The comparison is coefficient by coefficient in

$$
\sum_{\sigma\in\{1,\ldots,q\}^n}\prod_{ij\in E}
(1+v\,\delta_{\sigma_i,\sigma_j})
=\sum_{A\subseteq E}q^{c(A)}v^{|A|}.
$$

At $v=-1$ only proper colorings survive. The graphs are $K_4,C_4,C_5,K_{2,3}$,
the triangular and square prisms, and the Petersen graph with one vertex
deleted. There are 8,880 bond subsets and 362,885 labelled assignments across
all graph and color choices. C enumerates assignments as base-$q$ integers.
Python uses spin masks for two colors, groups higher-color assignments by
color permutations, and separately counts proper colorings by backtracking.
Both sides are checked for all 21 polynomials and their chromatic limits.

## Lee–Yang roots

```text
LY graph first rest P Q infinity signs_minus signs_plus V_minus V_plus finite
```

The ten graphs are $K_2,K_3,K_4,C_4,C_5,C_6,K_{2,3}$ and the 2×2, 2×3,
3×3 tori. Each uses the four uniform bond weights $1/2,1/3,2/3,3/5$.
The first edge has the weight `first` and every other edge has `rest`.
For $t_e=a_e/b_e$, multiply the fugacity polynomial by $\prod_e b_e$.
A configuration with $k$ down spins contributes to $[z^k]P$ the product
of $a_e$ on cut edges and $b_e$ elsewhere. Spin reversal gives positive
palindromic coefficients, verified directly.

If $P(-1)=0$, divide once by $z+1$ and set `infinity` to one. Call the
remaining polynomial $R$ of degree $d$. Expand

$$
Q(s)=(1-is)^d R\left(\frac{1+is}{1-is}\right).
$$

The calculation uses an indeterminate $y$ in place of $is$. All odd
coefficients must vanish before replacing $y^{2j}$ by $(-1)^j s^{2j}$.
Full degree checks that no additional root at $-1$ remains. The map is
bijective from the extended real line onto the unit circle, with infinity
corresponding to $-1$.

The Sturm chain starts at $Q,Q'$ and uses the negative remainder at
each step. C cancels positive factors during division so the signs agree
with rational division. The final nonzero constant certifies squarefreeness.
Leading signs, adjusted by degree parity at negative infinity, give the two
strings in each record. Their variation counts differ by the number of
distinct finite real roots. Across the ferromagnetic examples this accounts
for 176 finite roots and 16 at infinity. Every case has `finite` equal to $d$.

The single bond on $K_2$ with $t=2$ gives $Q=6+2s^2$. On $K_3$ the bond
between vertices zero and one has $t=3/2$ and the other two have $t=4/5$.
After removing $z+1$, the triangle gives $Q=202+2s^2$. Both chains count
zero real roots, leaving two off-circle zeros in each case.

## Driven Markov chains

```text
DRIVE name n steps weights paths unbalanced_pairs crooks_failures mass_F mass_R
      Z_ratio moment residual KL_lower KL_upper terminal terminal_lower terminal_upper
```

Each record occupies one line. Weights are flattened in time order. At time
$t$ let $Z_t=\sum_i w_i^{(t)}$ and $\pi_t(i)=w_i^{(t)}/Z_t$. The forward
process starts in $\pi_0$, quenches to the next weights at the current state,
then moves under the new kernel. The kernel at layer $t$ is
$M_t(i,j)=(\delta_{ij}+\pi_t(j))/2$, except that the first two-state
step fully refreshes from $\pi_1$. The reverse process starts in $\pi_T$,
moves under $M_t$ and then undoes the quench. Both verifiers check positive
normalized rows and the pairwise equality $w_i^{(t)}M_t(i,j)=w_j^{(t)}M_t(j,i)$.

For a path $\gamma=(x_0,\ldots,x_T)$ define the work factor

$$
r(\gamma)=e^{-\beta W}=\prod_{t=0}^{T-1}
\frac{w_{x_t}^{(t+1)}}{w_{x_t}^{(t)}} .
$$

Substituting detailed balance into the two path products cancels the
intermediate weights. The Crooks identity in this convention is
$P_F(\gamma)r(\gamma)=P_R(\tilde\gamma)Z_T/Z_0$.
Summing gives the Jarzynski moment $Z_T/Z_0$. Both path laws are normalized
independently. Python enumerates forward tuples. C recurses from each terminal
state using the reciprocal work factor. The four balanced records have
moments $1,5/4,3/2,4$ in file order.

For positive $p,q$, the function $g(p)=p\ln(p/q)-p+q$ has
$g(q)=g'(q)=0$ and $g''(p)=1/p$. Integrating the lower curvature bound on
the interval between $p$ and $q$, and using $\ln u\le u-1$ for the upper
bound, gives rational enclosures

$$
\frac{(p-q)^2}{2\max(p,q)}
\le g(p)\le\frac{(p-q)^2}{q}.
$$

Summing over normalized laws cancels the linear terms. With $p=P_F$ and
$q=P_R$ on paired paths, this encloses
$D(P_F\Vert P_R)=\beta\langle W\rangle+\ln(Z_T/Z_0)$ for the balanced
cases. The lower bound vanishes precisely when the path probabilities agree
everywhere. With full support, varying a single state in a path shows that
constant $r$ forces every quench to rescale all weights proportionally.
The `scale` protocol realizes this reversible equality exactly. No limiting
quasistatic approximation is used.

The `erase` protocol returns to equal bit energies with terminal law
$(5/8,3/8)$. Its divergence from the final uniform law equals the entropy
lost in units of the Boltzmann constant. The two intervals give a strict
partial-reset Landauer bound

$$
\beta\langle W\rangle\ \ge\ 1/6\ >\ 1/16\
\ge\ \ln 2-H_{\rm terminal}\ \ge\ 9/320.
$$

In `broken`, row one (zero-based) of the first refresh becomes uniform.
This also destroys stationarity of the target law. One pair fails detailed
balance, four of eight paths fail Crooks and the moment is $13/12$ against
a target of one. This example exhibits failure for that kernel. It does
not establish necessity of detailed balance for the Jarzynski identity.
