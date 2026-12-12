# Proofs and certificate equations

The identities below hold on the stated domains. The data give finite instances that can be checked with integers and reduced fractions. No finite sweep establishes the universal quantifiers.

## One orbital

Fix $\beta>0$. Write $w=e^{\beta(\varepsilon-\mu)}$ and $z=1/w$. Here $z$ is the activity **of this orbital**, including its energy factor. The usual gas fugacity is $e^{\beta\mu}$. We take $w$ itself as input, so the arithmetic is exact whenever $w$ is rational.

For $w>1$, put $a_\sigma=1/(w-\sigma)$ with $\sigma=-1,0,1$ for FD, MB and BE respectively. All denominators are positive. Subtracting gives

$$
a_0-a_{-1}=\frac{1}{w(w+1)},\qquad
a_1-a_0=\frac{1}{w(w-1)}.
$$

Both gaps are strictly positive. Thus $0<a_{-1}<a_0<a_1$ and $a_{-1}<1/2$. The wider domain $w>0$ gives $0<a_{-1}<1$ directly, including every finite $\mu$ above the level. At $w=1$ the FD mean is exactly $1/2$.

### Probability laws and number fluctuations

Let $K$ be the random count and put $a=E[K]$, $b=E[K^2]$. The reindexings below converge absolutely for $0<z<1$.

* **FD.** The Bernoulli weights of $0,1$ are $1/(1+z),z/(1+z)$. Thus $a=b=z/(1+z)$.
* **MB.** With $\lambda=z$, $P_k=e^{-\lambda}\lambda^k/k!$ sums to one by the exponential series. For $k\ge1$, $kP_k=\lambda P_{k-1}$. Summing this equation and then summing it weighted by $k$ gives $a=\lambda$ and $b=\lambda(1+a)$. The transcendental normaliser cancels before the rational checks.
* **BE.** The weights $P_k=(1-z)z^k$ sum to one by the geometric series. Shifting $P_{k+1}=zP_k$ in the first two moment sums gives $a=z(1+a)$ and $b=z(1+2a+b)$. Since $1-z>0$, these determine both moments uniquely.

In all three cases $a=a_\sigma$ and $b=(w+1)/(w-\sigma)^2$. Subtracting $a^2$ leaves

$$
\operatorname{Var}(K)=\frac{w}{(w-\sigma)^2}=a(1+\sigma a).
$$

The variance minus the mean is $-a^2,0,+a^2$, respectively. Equivalently, $E[K(K-1)]/a^2=0,1,2$ gives single-mode antibunching, Poisson statistics and bunching. The verifier checks the moment equations, both gaps, the variance and the signs independently on each row.

### Bose obstruction

At the lowest level $\varepsilon_0$, $\mu\ge\varepsilon_0$ implies $w\le1$. The unnormalised weights $z^k$ then fail even to tend to zero. At equality, take $w_m=1+1/m$ for positive integers $m$. The mean is exactly $m$, which proves divergence from above by monotonicity. For $0<w<1$ the continuation $1/(w-1)$ is strictly negative. Neither case defines a probability law. A null value records the pole, and the separate field **approach** evaluates $w_q$ for the row denominator $q$.

The strict condition $\mu<\varepsilon_0$ applies to a normalisable grand-canonical ground mode at positive temperature. Condensation can involve $\mu\to\varepsilon_0$ in a thermodynamic limit. Whether the excited states saturate depends on the spectrum and dimension. The pole alone cannot decide that question. See [Quantum gases, §3.5.3](https://www.damtp.cam.ac.uk/user/tong/statphys/statmechhtml/S3.html).

## Counts, exclusion and duality

For $g\ge1$ orbitals and $N\ge0$ particles, an FD state is an $N$-element subset. A BE state is a string of $N$ stars and $g-1$ bars. A labelled assignment is a function from the particles to the orbitals. Thus the three counts are

$$
F=\binom gN,\qquad B=\binom{N+g-1}N,\qquad L=g^N.
$$

$F=0$ exactly when $N>g$, whereas $B>0$ always. The corrected classical weight $L/N!$ need not be integral. Multiplying by $N!$ reduces the comparison to

$$
F N!=\prod_{j=0}^{N-1}\max(g-j,0)
\ \le\ \prod_{j=0}^{N-1}g
\ \le\ \prod_{j=0}^{N-1}(g+j)=B N!.
$$

The empty products and the one-factor products agree. For $N\ge2$ the factor at $j=1$ makes both inequalities strict, including when the left product vanishes.

Each orbital contributes $1+x$ for FD and $1+x+x^2+\cdots$ for BE. Multiply over orbitals and replace $x$ by $-x$ in the BE series. In formal power series,

$$
\left(\sum_{N\ge0} F(g,N)x^N\right)
\left(\sum_{N\ge0} (-1)^N B(g,N)x^N\right)=(1+x)^g(1+x)^{-g}=1.
$$

The coefficient of degree $N$ is therefore exactly $[N=0]$. The verifier builds both tables by adding one orbital at a time and checks every signed convolution.

## Pressure and a filled Fermi ball

Take a uniform ideal gas in $d\ge1$ dimensions with homogeneous kinetic dispersion $\varepsilon(p)=A|p|^s$, $A,s>0$. Hold the shape of the container fixed. At fixed mode labels $p$ scales as $V^{-1/d}$, so

$$
-V\,\partial_V\varepsilon=\frac{s}{d}\varepsilon.
$$

Sum over occupied modes at fixed occupations, then average the mechanical pressure $-\partial_V E$. Linearity gives $PV=(s/d)U$ for any of the three statistics with finite mean energy. $U$ excludes additive rest energies and interactions. In three dimensions this gives $2U/3$ for a quadratic dispersion and $U/3$ for a linear dispersion, including photons.

At zero temperature use the continuum density of states of the occupied momentum ball, with $x=|p|/p_F$. Angular and spin factors cancel. The number and energy integrals reduce to

$$
I_0=\int_0^1 x^{d-1}\,dx=\frac1d,\qquad
I_s=\int_0^1 x^{d+s-1}\,dx=\frac1{d+s}.
$$

Consequently $\bar\varepsilon_0/\varepsilon_F=I_s/I_0=d/(d+s)$ and $P_0/(n\varepsilon_F)=s/(d+s)$ for number density $n>0$. For $s=2$ the first three energy ratios are $1/3,1/2,3/5$. In three dimensions $(1/5)/(1/3)=3/5$ yields $P_0=2n\varepsilon_F/5>0$ even at $T=0$.

## Phonon heat capacity

Normalise each heat capacity by $3Nk_B$. Let $x$ be the corresponding characteristic temperature divided by $T$. Put $H=x/(e^x-1)=\sum_{k\ge0}B_k x^k/k!$ with the [convention $B_1=-1/2$](https://dlmf.nist.gov/24.2#E1). The apparent pole in the oscillator heat capacity is removable. Differentiating the Laurent series for $H/x$ gives

$$
E(x)=-x^2(H/x)'=\frac{x^2e^x}{(e^x-1)^2}
=\sum_{k\ge0}\frac{(1-k)B_k}{k!}x^k
=1-\frac{x^2}{12}+\frac{x^4}{240}-\frac{x^6}{6048}+O(x^8).
$$

For the three-dimensional Debye density, integrate each monomial with the radial weight. This multiplies its coefficient by $3/(k+3)$, so

$$
D(x)=\frac3{x^3}\int_0^x u^2 E(u)\,du
=1-\frac{x^2}{20}+\frac{x^4}{560}-\frac{x^6}{18144}+O(x^8).
$$

The expansions about zero hold for $|x|<2\pi$. To check $B_k$ separately, expand $\log(1+y)/y$ at $y=e^x-1$. The coefficient of $x^k/k!$ in $y^j$ is $j! S(k,j)$, where $S$ counts partitions into nonempty sets. Hence $B_k=\sum_{j=0}^k (-1)^j j!S(k,j)/(j+1)$. The verifier builds $S$ by inserting the last element into an existing set or its own singleton. It computes $E$ by inverting a second series,

$$
\frac{1}{E(x)}=\frac{2(\cosh x-1)}{x^2}
=1+\sum_{j\ge1}\frac{2x^{2j}}{(2j+2)!}.
$$

This last series converges for all real $x$. Every term after the constant is positive and increasing for $x>0$, so $0<E(x)<1$ and $E$ decreases there. The normalised average $D(x)=3\int_0^1 t^2 E(tx)\,dt$ satisfies $E(x)\le D(x)<1$. Continuity at zero and squeezing give the Dulong–Petit limit $3Nk_B$ from below for both solids as $T\to\infty$.

## Gibbs correction for equal volumes

Keep the two samples identical at the same positive density and temperature. One-particle factors independent of volume cancel. Without the divisor the multiplicity ratio is $(2V)^{2N}/(V^N)^2=4^N$, so the spurious entropy is $2Nk_B\log 2>0$. Including the factorials leaves

$$
R_N=\frac{(2V)^{2N}/(2N)!}{(V^N/N!)^2}=\frac{4^N}{\binom{2N}{N}}.
$$

Starting from $R_1=2$, the recurrence $R_{N+1}/R_N=(2N+2)/(2N+1)$ gives $2N+1\le R_N^2\le4N$ by induction. The lower step uses $(2N+2)^2>(2N+1)(2N+3)$ and the upper uses $4N(N+1)<(2N+1)^2$. Thus only $O(\log N)$ entropy remains.

For the sharp asymptotic let $I_m=\int_0^{\pi/2}\sin^m t\,dt$. Integration by parts gives $m I_m=(m-1)I_{m-2}$, starting at $\pi/2,1$. Consequently

$$
\frac{R_N}{2N+1}=I_{2N+1}<I_{2N}=\frac{\pi}{2R_N}<I_{2N-1}=\frac{R_N}{2N}.
$$

Hence $\pi N<R_N^2<\pi(N+1/2)$ and $R_N\sim\sqrt{\pi N}$. Removing the constraint of exactly $N$ particles on either side still changes the finite-system count.

## Cold oscillator and binary32

At $x=90$ let $t=e^{-90}$. The generator sums the exponential series for $e^{90}$ through degree 320. For the omitted terms, the ratio after the first is at most $90/322$, so the remainder is bounded above by term 321 divided by $1-90/322$. Reciprocation and outward rounding give two consecutive multiples of $2^{-256}$ enclosing $t$.

Independently, write $S_m=\sum_{j=0}^m(-90/128)^j/j!$. The alternating terms decrease, so $0<S_{49}^{128}<t<S_{48}^{128}$. The verifier proves both bounds lie strictly inside the recorded interval. Since $8100t/(1-t)^2$ increases on $(0,1)$, evaluating at the endpoints encloses the real heat capacity between positive rationals.

The reciprocal $1/t$ exceeds $2^{128}$. In binary32 with rounding to nearest and gradual underflow, the direct expression gives positive infinity divided by positive infinity. The shifted expression rounds $t$ to a subnormal and $1-t$ to one. The verifier predicts both native bit patterns by rounding rational endpoints with ties to even. The measured shifted result is positive but lies four binary32 steps below the correctly rounded real value.
