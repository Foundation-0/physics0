# Where does the reflection phase enter?

## Two radial equations

Write $D=\partial_{r_*}=(1-2M/r)\partial_r$ and $H_\pm=-D^2+V_\pm$. The physical exterior has $M>0$, $r>2M$, and integral $\ell\ge2$. Put

$$
\lambda=(\ell-1)(\ell+2)/2,\quad J=\lambda r+3M,\quad
f=1-2M/r,\quad A=\frac{\lambda(\lambda+1)}{3M}.
$$

The two potentials to be compared are specified independently of the transformation,

$$
V_-=f\left(\frac{\ell(\ell+1)}{r^2}-\frac{6M}{r^3}\right),\qquad
V_+=\frac{2f}{r^3 J^2}
\left[\lambda^2(\lambda+1)r^3+3\lambda^2Mr^2+9\lambda M^2r+9M^3\right].
$$

Why look for a first derivative? Comparing coefficients of $D$ in
$H_+(D+W)-(D+W)H_-$ forces $2DW=V_+-V_-$. Integrating gives the radial term in

$$
W=A+\frac{3M(r-2M)}{r^2J},\qquad
\beta_0=-A^2=-\frac{\lambda^2(\lambda+1)^2}{9M^2}.
$$

The coefficient of $r^{-2}$ in $W^2-DW+\beta_0$ must be $2(\lambda+1)$, so the additive constant is forced by $2A(3M/\lambda)=2(\lambda+1)$. Vanishing at infinity then fixes $\beta_0$.

For a direct verification put $B=3Mr^2J$, $N=BW$ and $T=rB^2$. With primes denoting ordinary $r$ derivatives, the verifier expands both sides of

$$
T V_\pm=r(N^2+\beta_0 B^2)\ \pm\ (r-2M)(N'B-NB')
$$

in $\mathbb Q[r,M,\ell]$. Every coefficient cancels and $T$ is positive throughout the exterior. With $L_-=D+W$ and $L_+=-D+W$, the product rule now gives

$$
L_+L_-=H_- -\beta_0,\qquad L_-L_+=H_+ -\beta_0.
$$

As a second test the verifier takes $L=sD+W$ from potential $V$ to $U$. The remaining derivative and scalar coefficients in $H_U L-LH_V$ are $s(U-V)-2DW$ and $(U-V)W-D^2W-sDV$. It clears and expands both for each direction. Multiplying just the radial term of $W$ by $101/100$ leaves the first forward coefficient $-2DW/100$ with the original $W$. Its value at $(r,M,\ell)=(3,1,2)$ is $-1/36450$.

The [geodesic calculation](../../certs/mechanics-relativity/general-relativity-schwarzschild-geodesic/geometry.py) uses the same exterior metric. Here the independent variable is the tortoise coordinate and the fields are parity perturbations. The [radiative transfer problem](../../certs/thermal-statistical/radiative-transfer-chandrasekhar) has a different operator.

## Which spectrum?

At energy $E\ne\beta_0$ the two maps on solution spaces are inverse after dividing the return map by $E-\beta_0$. This proves a bijection for boundary conditions carried by the maps. At $E=\beta_0$ a first-order solution is lost.

For the full real line in $r_*$ one can say more. Both potentials are bounded and nonnegative. For the axial potential use $\ell(\ell+1)r>6M$. Take $L_-$ on $H^1(\mathbb R)$ in $L^2$. Its adjoint is $L_+$ on the same domain since $W$ is bounded and real. Bounded $DW$ gives product domains $H^2$. Both products are bounded below by $A^2>0$, so $L_-$ has closed range and its adjoint has zero kernel. The polar decomposition therefore has a unitary factor $U$ and $H_+=U H_- U^*$. This gives isospectrality including multiplicities for these self-adjoint operators.

Use time dependence $e^{-i\omega t}$ and write $x=r_*$. For real $\omega>0$ the waves at $+\infty$ are $e^{-i\omega x}+R_- e^{i\omega x}$ and the transmitted wave at $-\infty$ is $T_-e^{-i\omega x}$. The potentials are integrable at each end, decaying exponentially at the horizon and as $x^{-2}$ at infinity. The usual scattering asymptotics include the first derivative. Since $W\to A$ at both ends, divide $L_-$ applied to this solution by $A-i\omega$. Then

$$
T_+=T_-,\qquad
R_+=\frac{A+i\omega}{A-i\omega}R_-
=\frac{-\beta_0-\omega^2+2iA\omega}{-\beta_0+\omega^2}R_- .
$$

The reflection multiplier has modulus one, with the reciprocal for opposite incidence. Both moduli agree. At zero frequency the two plane waves coincide. At $i\omega=\pm A$ one asymptotic multiplier vanishes. The calculation makes no assertion of a bijection of outgoing resonances at these exceptional frequencies or for arbitrary walls placed at finite radius.

## What does the duality do to the denominator?

For the square-lattice dual variables $t=\tanh K$ and $t^*=e^{-2K}$, put $M(t)=(1-t)/(1+t)$. Here $M$ denotes the map. Its chosen matrix has determinant $-2$ and square $2I$, so the projective action is an involution. The fixed equation $t^2+2t-1=0$ has one positive root $t_c=\sqrt2-1$ and one negative conjugate. Thus $e^{2K_c}=(1+t_c)/(1-t_c)=1+\sqrt2$ and $\sinh(2K_c)=1$. This recovers the [existing fixed-point calculation](../../certs/thermal-statistical/ising-transfer-matrix-onsager/certs/duality.py). Identifying a thermodynamic transition uses the Ising theory beyond this algebra.

Since $1/t_c=2+t_c$, the continued fraction is $[0;2,2,\ldots]$. Starting at $(0,1)$, the step $P(p,q)=(q,p+2q)$ generates its convergents by appending a partial quotient 2. In coordinates $(L,D)=(p+q,q)$ this multiplies $L+D\sqrt2$ by $1+\sqrt2$. Hence at index $k\ge0$

$$
N(p,q)=(p+q)^2-2q^2=(-1)^{k+1}.
$$

The lift $B(p,q)=(q-p,q+p)$ commutes with $P$. In the same coordinates it multiplies by $\sqrt2$. Thus $N(B(p,q))=-2N(p,q)$ and the image is primitive since the square of a common divisor must divide 2. These are two interleaved sequences. In fact $B(p_k,q_k)=(p_{k-1},q_{k-1})+(p_k,q_k)$ for $k\ge1$, by the first step and commutation. The dual is the mediant of consecutive convergents.

Subtract the actual fractions before taking a norm,

$$
\frac pq-M(p/q)=\frac{p(p+q)-q(q-p)}{q(p+q)}
=\frac{N(p,q)}{q(p+q)}.
$$

The absolute gap is $1/[q(p+q)]\le q^{-2}$. The doubled formula fails already at $1/2$. It **does** give the gap when starting from the primitive dual with absolute norm 2 and using its own numerator and denominator. This accounts for both factors without changing the indexing of the Pell equation.

## Can one cell constrain percolation on the infinite net?

[AREAS.md, lines 74–84](../../AREAS.md#L74-L84) asks for the CaB₆ boron network. Use the ideal equal-contact [construction](https://github.com/Foundation-0/incentre-lattices/blob/b5fe513609e2eef19bd6ff2c6b4a5e5a20cda98b/results/cab6-packing/PROOF.md) with one octahedron per cubic cell. Its six ports are $\pm h e_j$ relative to the cell centre, $h=1-\sqrt2/2$. Distinct axes in a cell give distance $\sqrt2 h=1-2h=\sqrt2-1$. Opposite ports are farther apart. In different cells a changed coordinate contributes at least $1-2h$, with equality only at facing ports in consecutive cells. Each vertex has four internal edges and a single bridge. Forgetting translations gives $K_6$ and loses the distinction between a return to the starting cell and a move to another cell.

Enter at a specified port and let $S(p)$ be the expected number of **other** ports connected to it inside that cell. Bonds are independent with probability $p$ in the bond model. In the site model condition on the entry being occupied and give each other site probability $p$ independently. For $n=12$ bonds or $n=5$ remaining sites, let $s_j$ sum the number of connected exits over all subsets of size $j$. Then

$$
S(p)=\sum_{j=0}^n s_j p^j(1-p)^{n-j}.
$$

| Model | $s_0,\ldots,s_n$ | Interval containing the root of $pS(p)=1$ |
|---|---|---|
| Bond | 0, 4, 56, 360, 1366, 3172, 4296, 3880, 2465, 1100, 330, 60, 5 | $(3473,3474)/10000$ |
| Site | 0, 4, 20, 30, 20, 5 | $(4513,4514)/10000$ |

The counts are raw subset sums, so no further binomial factor occurs. For sites, four exits are adjacent and the opposite exit also needs at least one of the four. This gives $S(p)=5p-p(1-p)^4$ independently. Coupling the subsets by inclusion shows $S$ is nondecreasing, positive for $p>0$, so each root is unique.

**Why is this a lower bound even on returning paths?** Explore the full internal component of a seed, then queue its untested outgoing bridges. For each queued attempt defer testing the bridge (bond model) or the destination (site model) until that attempt is processed. Discard attempts reaching an explored vertex or a known vacancy. Otherwise the independent crossing or occupation succeeds with probability $p$. In the destination cell reveal only the internal component reachable among remaining vertices. Previously explored components have already queued their exits. Their exposed boundaries are closed bonds or vacant sites. The unexplored internal variables are fresh, and deleting vertices can only reduce the number of newly reached exits relative to a fresh cell. The entry bridge cannot supply another new exit.

Consequently the conditional expected number of new attempts per processed attempt is at most $pS(p)$, including revisits. At most six attempts arise from the seed. If $pS(p)<1$ the expected total is at most $6/(1-pS(p))$. Each attempt adds at most six vertices, ruling out an infinite cluster through any fixed seed and hence anywhere by countability. The critical probability is therefore at least the indicated root in each model. The upper bracket endpoints bound these roots only. Exact thresholds, an Ising temperature and Madelung sums remain separate problems.

## What can a galaxy proxy identify?

The calibration relation at lines 35–56 was proposed on a separate branch (pinned [source](https://github.com/Foundation-0/physics0/blob/ff3530a8d6b9d821783f28570403c9c61a4116f0/research/continuation-20261112/README.md#L35-L56)). Exponentiate the conditional expression and write $v_i=V_{\rm peak}/V_{\rm flat}$, $m_i=M_{\rm tab}/M_{\rm true}$. For positive quantities the entire fibre of an unchanged proxy $Y_i=A E_i^q v_i^4/m_i$ is

$$
(A,q,v_i,m_i)\mapsto
(sA,q+\delta,t_i v_i,sE_i^\delta t_i^4 m_i).
$$

Substitution proves sufficiency. Taking ratios of two fits fixes $s,t_i,\delta$ and forces the displayed mass change, proving necessity. Integer shifts and rational positive inputs stay rational. Freezing the velocity still allows mass compensation. Freezing the mass still allows $t_i=E_i^{-\delta/4}$ when $s=1$. With a known relative calibration $v_i^4/m_i$ between two distinct $E_i$, taking their ratio instead determines $q$ uniquely for exact consistent data. The verifier checks compensation and its failure with both calibrations fixed and common amplitude unchanged. It infers no probabilities or fitted exponent from a survey. That would need independent calibration, joint errors and a selection model.

## Neighbouring tests and limits

* **Exceptional values.** Both values $i\omega=\pm A$ matter. The zero of one multiplier is the pole of the inverse. The two Pell signs likewise alternate, but the radial and arithmetic transformations have no common spectral conclusion.
* **Change of coordinates.** Multiplication by $\sqrt2$ gives an exact identity of the lifted coupling map with a quadratic-field map. Taking logarithms of the proxy instead turns a whole multiplicative fibre into a linear kernel.
* **Separate modes.** Testing only the outgoing wave loses the incoming normalisation. Testing just one calibration misses the compensating fourth power.
* **Failed extensions.** The norm two at a dual point explains the wrong gap for an original convergent. Omitting the crossing probability makes the proposed mean exceed one at both certified lower endpoints.
* **Where the comparison stops.** The contact distance and the Ising fixed point are the same algebraic number. The graph lacks the square lattice's planar duality argument. Inferring its critical temperature from that coincidence would require an independent statistical mechanics theorem.
