# Exact certificates for ideal magnetohydrodynamics

This repository checks Elsässer invariants, rotational jumps, magnetic divergence,
energy transfer and magnetosonic speed ordering in units with $\mu_0=1$.
Integer polynomial identities cover arbitrary inputs. The 587 rational records
exercise the formulas, degeneracies and counterexamples on explicit data.

## Run the checks

```sh
make check
```

Use Python 3.10 or newer, Make, `sha256sum` and a C11 compiler with GNU target
attributes, AddressSanitizer and UndefinedBehaviorSanitizer. Python uses only the
standard library. The build sets `OMP_NUM_THREADS=1`. On x86 the executable
checks CPU and OS support before using AVX2 or AVX-512F. Scalar runs everywhere.

- `make python` regenerates the corpus in temporary directories and compares every
  byte, verifies the records and replays a native trace. Each script runs under
  `python3 -I -B`, `python3 -I -O -B` and `python3 -I -B -W error`.
- `make native` checks every available backend. `make sanitize` repeats the tests
  with both sanitizers. `make bench` times the kernels.
- `make data` rewrites `data/*.jsonl` and `SHA256SUMS`. `make clean` removes builds.

`generate.py` and `verify.py` share no implementation. The generator scatters
edge contributions onto faces. The verifier reads the neighbors of each face,
checks every time level and computes each cell balance. `identities.py` expands
integer polynomials into monomials and checks every coefficient independently.
The C verifier uses separate data and reference calculations.

| Records | Count | Coverage |
|---|---:|---|
| `elsasser` | 168 | 100 strict inequalities, 32 of each nonzero polarization, 4 zero states |
| `walen` | 36 | Both signs, nonzero normal field, common tangential boost |
| `waves` | 300 | 200 oblique, 50 parallel including 10 double roots, 50 perpendicular |
| `ct` | 8 | Four steps per grid, 624 cell updates, integer and rational inputs |
| `forces` | 48 | Centered curls, Lorentz forces, Poynting fluxes and work |
| `monopole` | 27 | Three spacings, direct stress checks at the origin |

Each line holds one JSON object. Rationals use reduced strings such as `"-3/5"`
or `"7"`. Grid dimensions are integers. A field is a list of three component
arrays. The flat index is $x+n_x(y+n_y z)$.

## Energy and cross-helicity

Let $m>0$, $\rho=m^2$, $z^\pm=mv\pm B$, $E=(\rho|v|^2+|B|^2)/2$ and
$H_c=v\cdot B$. Direct expansion gives

$$
|z^+|^2+|z^-|^2=4E,\qquad |z^+|^2-|z^-|^2=4mH_c.
$$

The smaller squared norm is $2(E-|mH_c|)$. Thus $|mH_c|\le E$ with equality
exactly when at least one Elsässer vector vanishes. A nonzero equality state
has a single Alfvénic polarization. These pointwise identities alone give no
time evolution for a field or boundary conditions for global conservation.

For a stationary rotational discontinuity normal to $x$, take $\sigma=\pm1$,
constant $\rho,p,B_x,|B|$ with $B_x\ne0$, and a common tangential velocity $w$.
Then $v=\sigma B/m+w$ on each side, so $m[v]=\sigma[B]$ and $mv_x=\sigma B_x$.
The checker verifies the [Walén relation](https://doi.org/10.1029/2019JA027189)
and continuity of mass, induction, momentum and total energy flux for
$\gamma=5/3$. The jump energy flux includes internal energy.

## Curl, divergence and magnetic work

The [Evans–Hawley scheme](https://doi.org/10.1086/166684) assigns magnetic
fluxes to faces and electromotive forces to shared edges. Use unit spacing,
periodic boundaries, lower faces and forward differences $D_i^+f(p)=f(p+e_i)-f(p)$.
In two dimensions $n_z=1$ and all three components can evolve. For a common time
step $\tau$ and arbitrary edge field $\mathcal E$,

$$
B'=B-\tau\,\mathrm{curl}^+\mathcal E,\qquad
\mathrm{div}^+B'=\mathrm{div}^+B.
$$

Each of four vertices in 2D or twelve edges in 3D occurs twice with opposite
orientation in the divergence of the curl. The cancellation holds on a single
cell before any periodic identifications. Induction therefore preserves initial
zero divergence at every step. A control with a pre-existing monopole pair
checks that the pair persists.

Let $M=B+B'$ and $F_i(p)=(\mathcal E(p)\times M(p-e_i))_i$. A backward
difference uses $D_i^- f(p)=f(p)-f(p-e_i)$. The checker proves the local
magnetic energy balance with the factor of two cleared,

$$
|B'|^2-|B|^2+\tau\left(\mathrm{div}^+F+\mathcal E\cdot\mathrm{curl}^-M\right)=0.
$$

For collocated vectors it clears the stencil denominators and checks
$J=\mathrm{curl}_h B$, $(J\times B)\cdot B=0$,
$\mathcal E=-v\times B$, $\mathcal E\times B=|B|^2v-(v\cdot B)B$
and $\mathcal E\cdot J=v\cdot(J\times B)$.

### Two centered-difference obstructions

Matching centered differences commute. Two common ways to lose cancellation are
sampling a continuum field and mixing stencils.

1. Sample $B=(x^3,-3x^2y,1)$ at cell centers. Its continuum divergence is zero.
   Centered differences of spacing $h$ give $(3x^2+h^2)-3x^2=h^2$.
2. Start with $(0,0,1)$ and apply one unit curl update with
   $\mathcal E_z=-x^3y$. Centered radii $2h$ in $x$ and $h$ in $y$ give
   $B'=(x^3,-(3x^2+4h^2)y,1)$. A radius-$h$ divergence measures $-3h^2$.
   Using radius $h$ throughout gives zero.

At the origin both obstructed fields have zero centered curl. Direct centered
differencing of $BB^\mathsf{T}-|B|^2 I/2$ gives the nonzero parallel force
$B\,\mathrm{div}_h B$ there. This explicit stress calculation avoids assuming a
general discrete product rule.

### Floating-point drift

`drift.py` starts from $B=(10^6,0)$ on a periodic $3\times3$ grid. A single
vertex has $\mathcal E_z=1/100$ for eight unit steps. The first exact update
produces $10^6\pm1/100$ on two $x$ faces and opposite perturbations on two
$y$ faces. Rounding changes the stored increments by different amounts.

| Representation | First divergence at $(1,1)$ | Nonzero cell-steps |
|---|---:|---:|
| Integer hundredths | 0 | 0/72 |
| Binary32 | 5368709/536870912 | 32/72 |
| Binary64 | −5368709/576460752303423488 | 32/72 |

An independent rational round-to-nearest-even calculation checks the stored
faces. Their exact dyadic divergence already contains the residual. The four
signed errors at each step sum to zero, so a global sum would miss the failure.

## Magnetosonic ordering without roots

Write $A=a^2>0$, $C=b^2>0$ and $c^2+s^2=1$ for rational cosine and sine.
For the [MHD wave dispersion relation](https://farside.ph.utexas.edu/teaching/plasma/Plasma/node88.html)
$P(t)=t^2-(A+C)t+ACc^2$, put $\lambda_A=Cc^2$. Then

$$
\Delta=(A-C)^2+4ACs^2\ge0,\qquad P(\lambda_A)=-C^2c^2s^2\le0.
$$

The two real roots have positive sum and nonnegative product. Both are
nonnegative and neither exceeds their sum. A monic quadratic is nonpositive
between its roots, including the endpoints, so

$$
0\le\lambda_{\rm slow}\le\lambda_A\le\lambda_{\rm fast}\le A+C.
$$

For $cs\ne0$ every inequality is strict. For $s=0$ the factors are
$(t-A)(t-C)$, with a double root exactly when $A=C$. For $c=0$ the factors
are $t(t-A-C)$ and the Alfvén and slow speeds vanish. All comparisons use
squared speeds. The verifier never approximates a root.

## Native arithmetic and timing

Each backend checks 8,210 algebra lanes and 590,720 cell updates over 18 grids.
The scalar and SIMD kernels use `int64_t` arrays. An independent incidence
calculation checks faces and divergence. An expanded energy and discriminant
calculation checks the algebra. Every SIMD output is also compared byte for
byte with scalar, including tails. `build/mhd --dump` emits 19 algebra rows and
six grid steps for Python to replay.

The native domain has $1\le m\le255$, $|v_i|,|B_i|\le10^4$ and
$1\le A,C\le10^5$. The angle has a common denominator $1\le d\le65$.
The outputs include $2E,H_c,|z^\pm|^2$ and $d^2\Delta$. Each packed
multiplicand fits in 32 signed bits (magnitude at most 6,500,000).
Widening multiplication gives exact 64-bit products with AVX2 and AVX-512F.
The transport bound including benchmark warmup is
$6(10^{12}+1+4\cdot10^6\cdot1025)<2^{63}$.

Mutation tests change records after parsing, flip bits on stored faces and
diagnostics, inject an incorrect curl that still has zero divergence, and
check input bounds and all algebra outputs. A surviving fault fails the run.

The benchmark reports median CPU nanoseconds per cell or algebra lane and
speedup relative to scalar. It rotates backend order across seven trials,
warms up once and times 1,024 passes on $128\times32$ and $64\times8\times8$
grids or 2,048 algebra lanes. Setup and validation are outside the timed
interval. Automatic vectorization is disabled. Timings depend on the host.

[Apache License 2.0](LICENSE)
