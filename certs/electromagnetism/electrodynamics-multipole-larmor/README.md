# Exact Cartesian multipoles and radiation laws

A finite charge distribution keeps its dipole under every translation exactly when its net charge vanishes. Its quadrupole is independent of the origin exactly when both the charge and dipole vanish. This repository checks the translation laws as polynomial identities and gives rational counterexamples to comparisons made at different origins.

## Run the checks

Use Python 3.10 or later, Make, `sha256sum`, `cmp` and a C11 compiler with function target attributes, ASan and UBSan on Linux. Python uses only the standard library.

```sh
make check
make bench
```

`make check` sets `OMP_NUM_THREADS=1`. It verifies the full table manifest, regenerates the bytes in memory, and runs the generator and verifier with `-I -B`, `-I -O -B` and `-I -B -W error`. It then runs the optimised and sanitised native verifiers and checks source mutations in a temporary directory. `make regenerate` replaces the tables and `SHA256SUMS`.

| Table | Records | Contents |
| --- | ---: | --- |
| [moments](data/moments.jsonl) | 66 | Sources `[q,x,y,z]`, displacement and all ordered tensor components at two origins |
| [harmonics](data/harmonics.jsonl) | 5 | Ascending Legendre coefficients, Cartesian monomials and Gram rows |
| [powers](data/powers.jsonl) | 220 | 22 speeds through $9999/10000$ and ten values of $\cos^2\theta_{av}$ |
| [laws](data/laws.jsonl) | 1 | Two angular integrals and three self-force parameter sets |

Rationals use reduced strings with positive denominators. Tensors use row-major order with $x,y,z$ indexed from zero. [The generator](generate.py) sums Cartesian components and uses Rodrigues' formula. [The checker](verify.py) imports no generator code. It differentiates directional polynomials from the Legendre recurrence to recover every tensor entry. The native verifier constructs its own integer inputs and reference answers.

## Moments and translations

Write $Q=\sum q$, $p=\sum qx$, and $s=x\cdot x$ for each source position $x$. The quadrupole $A$ and octupole $O$ use the convention

$$
A_{ij}=\sum q(3x_i x_j-s\delta_{ij}),\qquad
O_{ijk}=\sum q\left[5x_i x_j x_k-s(x_i\delta_{jk}+x_j\delta_{ik}+x_k\delta_{ij})\right].
$$

Outside the source sphere, along a unit direction $n$, this gives

$$
4\pi\varepsilon_0\Phi(Rn)=
\frac{Q}{R}+\frac{p\cdot n}{R^2}+
\frac{A_{ij}n_i n_j}{2R^3}+\frac{O_{ijk}n_i n_j n_k}{2R^4}+O(R^{-5}).
$$

The checker tests symmetry, the matrix trace and all three pair contractions of $O$ at both origins. Under $x\mapsto x-d$, $Q'=Q$, $p'=p-Qd$, and

$$
A'_{ij}-A_{ij}=-3(d_i p_j+d_j p_i)+2(d\cdot p)\delta_{ij}
+Q(3d_i d_j-|d|^2\delta_{ij}).
$$

A symbolic unit source suffices because each identity is linear in the charges. For shifts $\pm e_x$, the even part of the change in $A_{xx}$ is $2Q$. The odd parts in $xx,xy,xz$ are $-4p_x,-3p_y,-3p_z$. Invariance under all shifts therefore forces $Q=p=0$. Substitution gives sufficiency. The cubic translation check projects the difference onto harmonic cubics and also certifies invariance of $O$ when all lower moments vanish.

For $Q\ne0$, choosing $d=(p-p_*)/Q$ produces any rational dipole $p_*$. Quadrupole changes can grow without bound, but the three displacement coordinates constrain the five independent components. For example, charge 2 at $(1,0,0)$ shifted by $(1,2,-1)$ takes $p_x$ from 2 to 0 and $A_{xx}$ from 4 to $-10$. This is a change of expansion origin. The physical field is unchanged at a fixed physical point.

## Solid harmonics

For $0\leq\ell\leq4$, the checker expands $H_\ell=r^\ell P_\ell(z/r)$ and tests $\Delta H_\ell=0$ coefficient by coefficient. The exterior kernel is $H_\ell r^{-2\ell-1}$. Applying

$$
\partial_i(f r^{-k})=(r^2\partial_i f-k x_i f)r^{-k-2}
$$

twice gives a zero Laplacian numerator away from $r=0$. Integrating products by monomial antiderivatives gives all 25 entries $\int_{-1}^1P_\ell P_m\,d\mu=2\delta_{\ell m}/(2\ell+1)$.

## Radiation

The dipole solid-angle mean is $\frac12\int_{-1}^1(1-\mu^2)\,d\mu=2/3$. The corresponding Larmor power is $P_L=2q^2a^2/(3\cdot4\pi\varepsilon_0c^3)$. The axial quadrupole pattern gives the unnormalised integral $\int_{-1}^1\mu^2(1-\mu^2)\,d\mu=4/15$.

The linear charges $(1,-2,1)$ at $x=(-1,0,1)$ and the square $q=xy$ at $(\pm1,\pm1,0)$ have zero charge and dipole. Their leading potential coefficients at order $R^{-3}$ are 2 along $e_x$ and $144/25$ along $(3/5,4/5,0)$ respectively, in units with the Coulomb constant removed. Angular nodes are possible. Static sources radiate no power.

To test [quadrupole radiation](https://kirkmcd.princeton.edu/examples/ph501/ph501lecture16.pdf), scale either configuration locally by $1+t^3$ in dimensionless time. The electric dipole stays zero and each velocity is radial, so the magnetic dipole also vanishes. At zero, $A'''=12A(0)$ and the transverse projection of $A'''n$ is nonzero for $n=(3/5,4/5,0)$. The electric quadrupole therefore leads the long-wavelength radiation for these motions.

For [power per unit emission time](https://ocw.mit.edu/courses/22-105-electromagnetic-interactions-fall-2005/68471df1fd5a40f89c646b152c9a3691_chap4.pdf), let $\mu$ be the direction cosine relative to velocity, $D=1-\beta\mu$ and $b=1-\beta^2$. The azimuthally averaged longitudinal and transverse kernels are $(1-\mu^2)/D^5$ and $[D^2-b(1-\mu^2)/2]/D^5$. Substituting $\mu=(x+\beta)/(1+\beta x)$ reduces both to polynomials times rational constants. Integrating and dividing by the zero-speed integral $4/3$ gives $\gamma^6$ and $\gamma^4$ at equal coordinate acceleration, with $\gamma^2=1/b$.

$$
\frac{P}{P_L}=\gamma^6(1-\beta^2\sin^2\theta_{av})
=\gamma^4(1+\gamma^2\beta^2\cos^2\theta_{av}).
$$

At equal force $F=\gamma m a_\perp=\gamma^3 m a_\parallel$, the squared accelerations differ by $\gamma^4$, so $P_\perp/P_\parallel=\gamma^2$.

## Runaway and pre-acceleration

For $m,\tau>0$, the free Abraham–Lorentz equation $m(a-\tau\dot a)=0$ has the growing mode $e^{t/\tau}$. Suppressing it by a future boundary condition gives

$$
a(t)=\frac{1}{m\tau}\int_t^\infty e^{-(u-t)/\tau}F(u)\,du.
$$

The checker verifies the root, kernel sign and both coefficients obtained by differentiating the integral. A unit step at zero gives $a(-\tau)=e^{-1}/m>0$ while the applied force is still zero. The sign follows from the exact exponent and amplitude. For smooth prescribed forces, first-order [Landau–Lifshitz reduction](https://arxiv.org/abs/1303.7120) gives $ma=F+\tau\dot F$, with residual $-\tau^2\ddot F$ in the original equation.

## Binary32 cancellation

At $R=10000$ on the positive $x$ axis, all distances are exact in binary32. Round each division and each addition to nearest, ties to even, in the listed order. Both sums become zero.

| Leading term | Ordered $(q,x)$ pairs | Exact $\sum q/(R-x)$ | Relative error through octupole |
| --- | --- | --- | --- |
| Dipole | `(-2048,-1), (-4095,1/2), (2048,1), (4095,-1/2)` | $19048204/1904761880952381$ | $<4\times10^{-13}$ |
| Quadrupole | `(5,-1), (-10,0), (5,1)` | $1/99999999000$ | $10^{-8}$ |

The checker rounds rational values on the binary32 lattice and cross-checks each result by packing a single-precision value. The series coefficients are exact. Adding the geometric remainder $\sum qx^4/[R^4(R-x)]$ recovers each direct rational sum exactly.

## Native verification and timing

The [C11 kernels](native/engine.c) accumulate raw second moments in 64-bit lanes. The [oracle](native/verify.c) projects each charge separately. Runtime CPU and operating-system feature checks select scalar, AVX2 or AVX-512F. Every available path must match both the oracle and the dispatched output byte for byte, including scalar tails.

* 8,195 rows contain eight charges each. Bounds of 8,192 on charge magnitude and 1,024 on coordinates and shifts keep raw second moments within $2^{38}$ after translation.
* 31,920 rows use $\beta=p/q$, $1\le p<q\le21$, and $\sin^2\theta=s/t$, $0\le s\le t\le16$, $t>0$. For the reduced ratio $N/D$, the kernels compare $t(q^2-p^2)^3 N$ with $q^4(q^2t-p^2s)D$. Each final factor is at most $16\cdot21^6<2^{31}$. Signed 32-by-32 multiplication yields full 64-bit products without requiring AVX-512DQ.
* Python rejects 235 mutations covering numeric fields, signs, encodings, witness substitutions and summation order. C rejects 201 input and output corruptions per path, including paired errors that preserve the equality under test.
* [Source mutations](mutate.py) change seven formulas in the generator, checker and scalar kernels, plus two SIMD formulas on supported hosts. Each change must trigger its expected diagnostic. Compilation failures do not count.

`make bench` reports median nanoseconds per row and speedup over scalar across seven trials with rotating execution order. It repeats 1,024 tensor rows 512 times or 4,096 power rows 2,048 times with warm caches. Automatic vectorisation is disabled. Verification runs outside the timed region.

[Apache-2.0](LICENSE)
