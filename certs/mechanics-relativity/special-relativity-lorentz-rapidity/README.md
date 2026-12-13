# Exact rational Lorentz boosts and scattering

This repository checks 976 special-relativity certificates with integers and
`fractions.Fraction`. It also proves the collinear and orthogonal composition
identities by polynomial interpolation. A C11 engine compares scalar, AVX2
and AVX-512F results bit for bit.

## Run

```sh
make check
```

Use Python 3.10 or later, Make, `sha256sum`, `diff` and a C11 compiler with
function target attributes, ASan and UBSan. The build uses the Python
standard library and needs no network access. On x86, runtime feature checks
select supported kernels. The scalar kernel also runs on its own.

`make check` sets `OMP_NUM_THREADS=1`, verifies [SHA256SUMS](SHA256SUMS),
regenerates the datasets in a scratch directory and compares every byte.
It runs the proofs, record checks and native cross-check under `-I -B`, `-I -O -B`
and `-I -B -W error`. It then checks optimized and sanitized binaries,
injects faults and prints throughput. `make bench` repeats the timing step.
`make regen` rewrites the tracked JSONL files and manifest.

| Records | File | Coverage |
| ---: | --- | --- |
| 136 | [boosts](data/boosts.jsonl) | 17 signed half-rapidities × 8 unit directions |
| 289 | [collinear](data/collinear.jsonl) | All ordered pairs, 122 superluminal Galilean sums in magnitude |
| 289 | [wigner](data/wigner.jsonl) | 256 nonzero rotations and 33 identity controls |
| 24 | [chains](data/chains.jsonl) | 3–9 steps, three causal classes per chain |
| 96 | [scattering](data/scattering.jsonl) | 48 elastic and 48 inelastic events, each in two frames |
| 72 | [compton](data/compton.jsonl) | 12 photon directions, three energies and two rest masses |
| 64 | [annihilation](data/annihilation.jsonl) | 16 threshold cases and 48 strict inequalities |
| 6 | [drift](data/drift.jsonl) | Three timelike inputs per precision |

Each line is a compact JSON object with sorted keys. Rational values are
reduced strings such as `"3/5"` and `"0"`. Matrices are arrays of rows.
The [generator](generate.py), [verifier](verify.py), [polynomial proof](proofs.py)
and [native engine](native/) share no implementation code. The verifier
constructs boosts by two Minkowski reflections, inverts matrices by row
reduction and reconstructs Cayley rotations from their defining equations.

## Boosts and the light cone

Set $c=1$ and $\eta=\operatorname{diag}(1,-1,-1,-1)$. Active transforms
act on columns $(t,x,y,z)^T$, with positive time-space entries for positive
axis boosts. A rational $u=\tanh(\varphi/2)$ with $|u|<1$ gives

$$
\beta=\frac{2u}{1+u^2},\qquad
g=\gamma=\frac{1+u^2}{1-u^2},\qquad
h=\gamma\beta=\frac{2u}{1-u^2},\qquad g^2-h^2=1.
$$

The inverse parameter is $u=h/(1+g)$. This covers exactly the rational
signed speeds with rational $\gamma$. For rational unit axis $n$, put
$w=hn$. The boost is

$$
B=\begin{pmatrix}g&w^T\\w&I+ww^T/(1+g)\end{pmatrix}.
$$

On the plane spanned by time and $n$, its block is
$\left(\begin{smallmatrix}g&h\\h&g\end{smallmatrix}\right)$.
It fixes both transverse directions. Thus $B^T\eta B=\eta$,
$\det B=1$, $B_{00}\ge1$ and $B^{-1}=B(-u,n)$. For a nonzero future causal
vector, $t'\ge(g-|h|)t>0$. For the antisymmetric cross-product matrix $K$
of a rational vector $a$, $(I+K)(I-K)^{-1}$ is orthogonal with determinant
one since $\det(I\pm K)=1+a^Ta$. It fixes time when embedded spatially.
These properties persist under every finite composition. Each chain checks
the interval and causal time sign after every step. Spacelike time can
change sign.

Collinear boosts multiply their null eigenvalues $(1+u)/(1-u)$.
Hence $u_{12}=(u_1+u_2)/(1+u_1u_2)$ and
$\beta_{12}=(\beta_1+\beta_2)/(1+\beta_1\beta_2)$. Closure follows from
$(1+u_1u_2)^2-(u_1+u_2)^2=(1-u_1^2)(1-u_2^2)>0$.
At $3/5$ and $4/5$, Einstein addition gives $35/37$ and Galilean addition
gives $7/5$.

## Order and the Thomas–Wigner angle

Write $g_i=\gamma_i$ and $h_i=g_i\beta_i$. Suppressing the fixed $z$ axis,

$$
M=B_yB_x=
\begin{pmatrix}
g_xg_y & g_yh_x & h_y\\
h_x & g_x & 0\\
g_xh_y & h_xh_y & g_y
\end{pmatrix}.
$$

Reversing the order gives $M^T$. The $yx$ entry of $M-M^T$ is $h_xh_y$.
Every nonzero orthogonal pair therefore has an asymmetric product, whereas
every pure boost is symmetric. Pure boosts fail closure. Acting on a rest
particle gives velocities $(\beta_x/g_y,\beta_y)$ and
$(\beta_x,\beta_y/g_x)$ in the two orders.

For $M=RB_{\rm eff}$, $R$ fixes time, so the first row of $M$ specifies
the right boost. Its velocity is $(\beta_x,\beta_y/g_x,0)$.
Multiplying by $B_{\rm eff}^{-1}$ on the right gives a spatial rotation
with $R_{xy}=-\sin\theta$ and

$$
\cos\theta=\frac{g_x+g_y}{1+g_xg_y},\qquad
\sin\theta=\frac{h_xh_y}{1+g_xg_y},\qquad
\tan\theta=\frac{h_xh_y}{g_x+g_y}.
$$

The sign follows the boost order. The magnitude of the sine agrees with
[the perpendicular-boost derivation, Eq. (6)](https://arxiv.org/pdf/1102.2001#page=9).
For $\beta_x=3/5$, $\beta_y=4/5$, the exact pair is $(35/37,12/37)$.
The tangent is $12/35$. Adding $g_xg_y-1$ to the tangent denominator gives
$1/4$ and fails for every nonzero orthogonal pair.

[proofs.py](proofs.py) clears denominators in the two half-rapidities.
Each difference has degree at most six in each variable, including every
entry of the factorization. Vanishing on seven distinct points per variable
forces the zero polynomial by applying the univariate root bound twice.
The grid includes formal polynomial probes outside the physical domain.

## Scattering and single photons

For $p_i^2=m_i^2$, set $s=(p_1+p_2)^2$, $t=(p_1-p_3)^2$ and
$u=(p_1-p_4)^2$. Expansion gives

$$
s+t+u-\sum_i m_i^2=2p_1\cdot(p_1+p_2-p_3-p_4).
$$

The verifier checks all four conservation components separately because
an imbalance orthogonal to $p_1$ also gives zero. Linearity and metric
preservation leave all three squares unchanged. The verifier derives the
lab-to-center-of-momentum boost from the total incoming four-momentum and
checks the forward and inverse maps for every particle.

For a stationary electron $p$ and photons $k,k'$, the recoil shell
$(p+k-k')^2=m_e^2$ gives $m_e(E-E')=EE'(1-\cos\theta)$.
Dividing by $m_eEE'$ gives the checked shift
$1/E'-1/E=(1-\cos\theta)/m_e$.

Two future-directed particles of equal positive mass $m$ have total square
$2m(m+E_2^*)\ge4m^2$ in the first particle's rest frame. Equality requires
identical four-velocities. This excludes a lone real photon on the other
side of either reaction in vacuum.

## Floating-point witnesses

At $\beta=1-2^{-25}$, the exact gap is $(2^{26}-1)/2^{50}$.
Its reduced numerator is 3 modulo 4, so $\gamma$ is irrational.
With $E=4096$ and $p_x=E\beta$ the exact mass squared is $1-2^{-26}$.
The speed rounds to one at the binary32 midpoint. Binary64 preserves both
the gap and mass squared here.

For exact unit mass take $E=(D+D^{-1})/2$, $p=(D-D^{-1})/2$.
Use $D=2^{13}$ for binary32 and $D=2^{28}$ for binary64. In each case
$\beta=p/E$ rounds to one and the axial mass squared rounds to zero.
Splitting the momentum into $(45p/53,28p/53,0)$ gives a negative
$(E^2-p_x^2)-p_y^2$ of $-1/2$ and $-1$, respectively.
Grouping the spatial squares first gives zero in both cases.
[generate_drift.py](generate_drift.py) rounds each input and operation
in the target format. The verifier reproduces these particular results
with exact rational rounding to nearest, ties to even.

## Native engine

`build/relativity --oracle` reads 41 decimal integers per line. Supply
$D$, the 16 row-major entries of $A$, two vectors $p,q$ and four scattering
vectors $r_1,\ldots,r_4$. The transform is $A/D$. Each output line holds
$p\cdot q$, the four components of $Ap$, $(Ap)^2-D^2p^2$, $s,t,u$ and
$s+t+u-\sum r_i^2$. The last four values use the same momentum scale
squared. The interface accepts nonphysical rows to test residuals.

| Input | Accepted range per component |
| --- | ---: |
| $D$ | 1 to 1,024 |
| $A$ | ±1,024 |
| $p,q$ | ±250,000 |
| $r_i$ | ±250,000,000 |

The engine checks bounds before dispatch. Signed 32-bit operands widen
to 64-bit products. The largest possible transformed component is
1,024,000,000. Absolute interval and sum-rule residuals are bounded by
$4.456448\times10^{18}$ and $4\times10^{18}$. All intermediates fit
`int64_t`. AVX-512F needs no 64-bit vector multiply extension.

The C sweep checks 266,200 choices of $h/d$ with integer three-vector $h$,
$1\le d\le22$ and $h^Th<d^2$, plus 1,176 stress rows. [crosscheck.py](crosscheck.py) checks
all ten outputs against unbounded arithmetic on 192 scaled event rows
and 513 adversarial rows. It also sends 89 invalid streams.
Mutation tests change certificate fields, native inputs, bounds, output
bits and selected operators in temporary source copies.

The benchmark reports median process CPU time over seven samples per
available path. Automatic vectorization is disabled. Each sample runs
the ten-output kernel 8,192 times on
the same 512 rows. It rotates path order, checks output after each sample
and excludes parsing and validation from timing. Speedups depend on the
host and describe a hot batch.

Licensed under [Apache-2.0](LICENSE).
