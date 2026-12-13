# Exact 1D scattering and periodic transfer matrices

This repository checks current conservation, reciprocity, cavity resonances and Bloch bands in exact rational arithmetic. A second experiment tracks the loss of precision in long evanescent stacks. The C11 kernels check bounded integer instances with scalar, AVX2 and AVX-512F arithmetic.

## Reproduce

Use Python 3.10 or later, Make, `sha256sum` and a C11 compiler with target attributes, ASan and UBSan. Python uses only the standard library.

```sh
make check       # digests, regeneration, Python checks, native checks, sanitizers
make bench       # median process CPU time and speedup relative to scalar
make regenerate  # rewrite the two tables and data/SHA256SUMS
make clean
```

`make check` sets `OMP_NUM_THREADS=1`. It runs each script with `-I -B`, `-I -O -B` and `-I -B -W error`. Tests raise errors explicitly. Runtime CPU detection selects the available x86 vector paths. The scalar checks always run.

| Check | Cases per run |
| --- | ---: |
| Scattering stacks, including 30 pairs of cavity spacings | 150 |
| Individual steps with rational flux normalization | 4 |
| Periodic cells, split into 17 passbands, 12 gaps and 8 edges | 37 |
| Direct powers, each cell at every length from 1 to 32 | 1,184 |
| Perfect Bloch transmissions with reflecting cells | 108 |
| Deep stack prefixes in exact and floating-point arithmetic | 256 |
| Native matrix products | 4,950 |
| Native polynomial and discriminant checks | 2,376 |

## Independent exact calculations

[generate.py](generate.py) multiplies real matrices acting on $(\psi,\psi')$ from right to left. It matches the exterior waves only at the endpoints. [verify.py](verify.py) builds Gaussian-rational traveling-wave matrices from local interface and propagation factors. It also composes scattering amplitudes directly. The two scripts share data and conventions, with no shared implementation.

The [scattering table](data/scattering.jsonl) contains the lead wave number, layers in physical order, row-major state map, complex pairs $(r_L,t_L,r_R,t_R)$ and transmission probability. The [band table](data/bands.jsonl) stores the cell, half trace, band and ten sampled powers per cell. Rationals are reduced strings. Phase parameters and cell counts are integers. The verifier checks the [digests](data/SHA256SUMS), both representations and every stored amplitude or power.

For a wave layer, $q>0$ is its local wave number. Choose integers $a,b$ with $a^2+b^2>0$. Then

$$
z=c+is=\frac{a^2-b^2+2iab}{a^2+b^2},\qquad
P(z)=\operatorname{diag}(\bar z,z).
$$

The identity $(a^2-b^2)^2+4a^2b^2=(a^2+b^2)^2$ gives unit modulus. The real state map is $\left(\begin{smallmatrix}c&-s/q\\qs&c\end{smallmatrix}\right)$. An evanescent layer uses $q=i\kappa$ and $z=1/h$, where $h=\exp(\kappa L)>1$ is supplied as a rational. Its propagation matrix is $\operatorname{diag}(h,1/h)$.

A delta with derivative jump $2\Omega\psi$ has $g=\Omega/k$. Its transfer matrix and the interface from $p$ on the left to $q$ on the right are

$$
D(g)=\begin{pmatrix}1+ig&ig\\-ig&1-ig\end{pmatrix},\qquad
J(p,q)=\tfrac12\begin{pmatrix}1+q/p&1-q/p\\1-q/p&1+q/p\end{pmatrix}.
$$

A finite slab has map $J(k,q)P J(q,k)$. Inserting zero-length lead regions between slabs preserves the product since $J(p,k)J(k,q)=J(p,q)$. A lone step with real, unequal wave numbers has determinant $q/p$ and flux law $|r_L|^2+(q/p)|t_L|^2=1$. Multiplying its transfer matrix by $\sqrt{p/q}$ gives unit determinant. Four steps with a square velocity ratio test this normalization in $\mathbb Q(i)$.

With equal propagating leads the real map belongs to $\mathrm{SL}(2,\mathbb Q)$. The wave map from right to left $M=\left(\begin{smallmatrix}A&B\\C&D\end{smallmatrix}\right)$ satisfies $\det M=1$ and $M^\dagger\sigma_z M=\sigma_z$. Solving for outgoing amplitudes gives

$$
(r_L,t_L,r_R,t_R)=(C,1,-B,\det M)/A.
$$

The tests check both flux sums, orthogonality of the scattering columns and $t_L=t_R$. For two adjacent blocks $X,Y$, eliminating the internal waves gives the Redheffer star product. Put $d=1-r_R^X r_L^Y$. Then

$$
t_L=\frac{t_L^Y t_L^X}{d},\quad
t_R=\frac{t_R^X t_R^Y}{d},\quad
r_L=r_L^X+\frac{t_R^X r_L^Y t_L^X}{d},\quad
r_R=r_R^Y+\frac{t_L^Y r_R^X t_R^Y}{d}.
$$

The verifier compares this result with the transfer product at every prefix. It also compares left-associated and right-associated star products.

## Fabry–Pérot cavities

For $D(g)P(z)D(g)$ the upper off-diagonal entry is $2ig(c+gs)$. Thus the transmission probability is $1/[1+4g^2(c+gs)^2]$. Taking $a=1$, $b>1$ and $g=(b^2-1)/(2b)$ cancels reflection exactly. With $b=2001$, each mirror transmits less than one part per million, yet the pair transmits with probability one. Detuning to $z=i$ gives $1/(1+4g^4)$.

Two matched evanescent slabs with $\kappa=k$ give a separate exponential test. At $z=i$ the reflections cancel. At $z=-1$ the slabs act as one of double thickness, giving $4/(h^2+h^{-2})^2<4h^{-4}$. The table uses $h=2^m$ for every $m=2,\ldots,16$.

## Kronig–Penney and layered cells

Write $\tau=\operatorname{tr}(M)/2$ and $\beta=|B|^2$. A Dirac comb has $\tau=c+gs$. Set $U_{-1}=0$, $U_0=1$ and $U_{j+1}=2\tau U_j-U_{j-1}$. Cayley–Hamilton and the current metric give

$$
M^N=U_{N-1}M-U_{N-2}I,\qquad
|t_N|^2=\frac{1}{1+\beta U_{N-1}^2}.
$$

* **Passband** $|\tau|<1$. With $\lambda=\tau+i\sqrt{1-\tau^2}$, the sequence $U_{N-1}=(\lambda^N-\lambda^{-N})/(\lambda-\lambda^{-1})$ oscillates. For $u=U_{N-1}$ and $v=U_{N-2}$ the recurrence preserves $(\tau u-v)^2+(1-\tau^2)u^2=1$. Hence $|t_N|^2\ge(1-\tau^2)/(1-\tau^2+\beta)>0$. Exact resonances occur for even $N$ at $\tau=0$ and multiples of three at $\tau=\pm1/2$. Other passband phases can approach perfect transmission without attaining it at any finite length.
* **Gap** $x=|\tau|>1$. Parity reduces the magnitude to $U_j(x)$. Starting at $0,1$, the recurrence gives $U_{j+1}(x)>(2x-1)U_j(x)$ by induction. Since $\beta\ge x^2-1>0$, transmission decreases to zero at least exponentially.
* **Edge** $\tau=s=\pm1$. The nilpotent part satisfies $(M-sI)^2=0$. Hence $M^N=s^{N-1}[NM-s(N-1)I]$ and $|t_N|^2=1/(1+\beta N^2)$. Six cells have linear Jordan growth. The two scalar cells $M=\pm I$ stay transparent.

## Floating-point obstruction

[obstructions.py](obstructions.py) rounds each real operation to the selected precision. It compares naive transfer multiplication with a star product initialized from reciprocal single-layer amplitudes. Each trial repeats a matched slab with $h$ as below, both alone and between deltas of strengths $g_L=3/4$, $g_R=5/4$. An independent rational closed form uses $h^N$ at all 64 prefixes.

| Format | $h$ | First determinant error above 0.1 | First nonfinite transfer | Largest star flux error |
| --- | ---: | ---: | ---: | ---: |
| binary32 | 10 | 4 | 39 | $2.92\times10^{-7}$ |
| binary64 | 520000 | 2 | 54 | $2.58\times10^{-16}$ |

Recomputing $t_R=\det(M)/A$ from the rounded matrix amplifies cancellation in the determinant. With endpoint deltas, the right flux error exceeds 300 at layer 8 in binary32 and 2,800 at layer 3 in binary64. Enforcing reciprocity can avoid this particular determinant subtraction. It cannot keep the growing transfer entries finite.

All stored star amplitudes in these trials lie strictly inside the unit disk. Exact norms of their rounded components give flux errors below four machine epsilons. Transmission eventually rounds to zero at layer 45 or 46 in binary32 and layer 57 in binary64. Flux accuracy alone cannot guarantee relative accuracy for such a small amplitude.

## Native arithmetic and fault tests

The [native verifier](native/verify.c) generates its own fixtures. It compares each implementation with independent basis-wave propagation and a companion matrix power. It also compares all vector results bitwise with scalar, including unaligned ranges and scalar tails.

* Products use two permutations of $D(p/q)P(z)$ with $|p|\le7$, $1\le q\le6$, $1\le a\le5$ and $|b|\le5$. Both components of $\det(\text{numerator})-d^2$ must vanish for product denominator $d$.
* For trace $t/d$ with $|t|\le16$ and $1\le d\le8$, the polynomial kernel computes $X_n=d^n U_n(t/(2d))$ for degrees 0 through 8. The recurrence is $X_{n+1}=tX_n-d^2X_{n-1}$. The sign of $4d^2-t^2$ classifies the band.

All columns and accumulators are signed 64-bit integers. The [vector kernels](native/lanes.h) use signed widening 32-by-32 multiplication. Even with injected input faults, product components are bounded by $4\cdot651^2$, denominators by $301^2$ and determinant defects by $2^{44}$. Induction gives $|X_n|\le20^n$, so the last multiply takes at most $20^7<2^{31}$ and the result is below $2^{35}$. These bounds apply to the generated domain. Arbitrary 64-bit operands are outside it.

Python rejects 150 exact-data or algebra faults and 12 numerical faults. C tests 54 corruptions per backend across matrix entries, denominators, traces, scales and output bits. The benchmark disables scalar autovectorization, rotates backend order and reports medians of seven samples. Each sample repeats 256 rows 3,000 times for products or 8,000 times for degree-eight Bloch checks. Results are checked after timing.

[Apache-2.0](LICENSE)
