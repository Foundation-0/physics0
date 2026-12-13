# Radiative transfer and Chandrasekhar discrete ordinates

Unit view-factor row sums alone cannot guarantee energy balance in a diffuse grey enclosure model. In the three-wall example below, the radiosity equations hold exactly while the net outward heat rate is $1/5$. A second obstruction occurs in a purely absorbing cell where diamond difference gives $-1/5$ for a unit incident intensity.

## Reproduce

```sh
make check
```

Use a Linux environment with Python 3.10 or later (standard library only), Make, `sha256sum` and a C11 compiler supporting the flags in the [Makefile](Makefile), including ASan and UBSan. The build uses no global SIMD target. Runtime CPU checks enable AVX2 and AVX-512F where available. The scalar path always runs.

`make check` sets `OMP_NUM_THREADS=1`, checks [SHA256SUMS](SHA256SUMS), regenerates all 250 records in memory and verifies the published data and every native result in three interpreter modes. It also runs both sanitizers, fault injections, source mutations and a single-thread benchmark. Any failed check stops the build.

| Command | Scope |
| --- | --- |
| `python3 -I -B verify.py` | Check the three JSONL files and reject corrupt records without running the generator |
| `make python` | Repeat generation and verification with `-I -B`, `-I -O -B` and `-I -B -W error`, including the native cross-check |
| `make sanitize` | Run all available C implementations under ASan and UBSan |
| `make mutants` | Alter formulas in temporary source copies, then require specific failures |
| `make bench` | Verify and time each available kernel against scalar |
| `make data` | Replace the datasets and manifest explicitly |

[The generator](generate.py) solves linear systems over `fractions.Fraction`. The [checkers](certs) import no generator code. They substitute the stored solutions into the governing equations, test physical constraints and recompute residuals independently. Exact scalars use reduced rational strings. Floating results use hexadecimal bit patterns.

## Diffuse grey enclosures

[The enclosure data](data/enclosures.jsonl) contain 73 valid systems of 3 to 8 surfaces, including 34 black walls and 12 isothermal systems. These are algebraic view factors. Geometric realisability of a particular surface layout is outside the certificate.

Write $G_i=\sum_j F_{ij}J_j$ for irradiation, $\rho_i=1-\varepsilon_i$ and $M=I-\operatorname{diag}(\rho)F$. For $F\ge0$, $F\mathbf 1=\mathbf 1$ and $0<\varepsilon_i\le1$, each diagonal dominance margin is

$$
M_{ii}-\sum_{j\ne i}|M_{ij}|=1-\rho_i\sum_j F_{ij}=\varepsilon_i>0.
$$

This includes self-view. Since $\lVert\operatorname{diag}(\rho)F\rVert_\infty=1-\min_i\varepsilon_i<1$, the inverse is a convergent sum of nonnegative matrix powers. The unique solution of $MJ=\varepsilon\odot E_b$ is nonnegative for $E_b\ge0$ and rational for rational input. A constant $E_b=E_0\mathbf 1$ gives $J=E_b$ by substitution and uniqueness.

For $A_i>0$, the outward heat rate is

$$
q_i=A_i(J_i-G_i)=A_i\varepsilon_i(E_{b,i}-G_i)
=A_i\sum_j F_{ij}(J_i-J_j).
$$

Equivalently $q_i=A_i\varepsilon_i(E_{b,i}-J_i)/\rho_i$ when $\rho_i>0$. At a black wall $J_i=E_{b,i}$ and the irradiation form remains defined. Isothermal rates vanish individually. For general temperatures, reciprocity $A_iF_{ij}=A_jF_{ji}$ cancels each unordered pair, so $\sum_i q_i=0$ exactly.

The final two records have unit areas, $\varepsilon_i=1/2$, $E_b=(1,2,4)$ and initially zero diagonal with all other factors $1/2$. Each changes just one condition.

| Change, indexing from 1 | Condition lost | Exact $J$ | $\sum_i q_i$ |
| --- | --- | --- | --- |
| $F_{12}=3/4,\ F_{13}=1/4$ | Reciprocity | $(42,54,74)/25$ | $1/5$ |
| $F_{12}=F_{21}=1/4$ | Unit row sums | $(13/9,17/9,17/6)$ | $5/6$ |

For a deficient row the pairwise expression needs the additional term $A_i J_i(1-\sum_j F_{ij})$. The checker accounts for both defects separately.

### Rounding at small emissivity

The first enclosure has three unit areas, zero self-view, equal off-diagonal factors, $E_b=(1,20,900)$ and $\varepsilon_i=10^{-5}$. Gaussian elimination uses the listed row order, separate products and subtractions, and left-to-right summation. [The independent replay](certs/rounding.py) rounds exact rational intermediates to nearest with ties to even and checks [every stored bit](data/rounding.jsonl).

| Arithmetic | Net from $A_i\varepsilon_i(E_{b,i}-J_i)/\rho_i$ | Net from $A_i(J_i-G_i)$ |
| --- | ---: | ---: |
| Rational | 0 | 0 |
| Binary32 | $1.26138329506\times10^{-5}$ | $3.0517578125\times10^{-5}$ |
| Binary64 | $-1.89648644011\times10^{-14}$ | $-5.68434188608\times10^{-14}$ |

The constant mode has eigenvalue $\varepsilon$ here. The observed imbalance depends on the arithmetic and evaluation order.

## Plane-parallel transport

[The transport data](data/transport.jsonl) cover 33 conservative slabs with 179 cells and 212 faces, 105 single-cell tests and 35 absorbing slabs. Positive nodes $0<\mu_m<1$ occur in opposite pairs with pair weights $w_m>0$ summing to one. Each direction carries $w_m/2$. With $I_m^\pm$ the face intensities,

$$
(J,H,K)=\tfrac12\sum_m w_m
\left(I_m^++I_m^-,\ \mu_m(I_m^+-I_m^-),\ \mu_m^2(I_m^++I_m^-)\right).
$$

The normalised flux is $H$. For nonnegative intensities and $J>0$, $K/J$ is a convex combination of $\mu_m^2$, hence lies in $[0,1]$. The rational two-stream rules use $\mu=1/2$ or $2/3$. The four-stream rules reproduce $\sum_m w_m\mu_m^2=1/3$ exactly, giving $K/J=1/3$ for isotropic light. One uses nodes $(1/4,3/4)$ and weights $(11/24,13/24)$.

For pure isotropic scattering the step scheme sets $S_i$ equal to the weighted angular mean of both outgoing rays in each pair. Summing $\mu_m(I_{\rm out}-I_{\rm in})=\Delta\tau_i(S_i-I_{\rm out})$ with both directions weighted by $w_m/2$ gives $H_{i+1/2}-H_{i-1/2}=0$. The generator solves the coupled source equations with incoming data at both boundaries. The verifier checks each ray and each face, including nonzero flux in both senses.

The separate Gauss $S_2$ rule uses $\mu^2=1/3$ without rounding the irrational node. Reconstruct $I^\pm=J\pm\sqrt{3}H$. Nonnegativity follows from $J>0$ and $J^2\ge3H^2$, with equality allowing a zero ray. The two diamond balances reduce to $\Delta H=0$ and $\Delta K=-\Delta\tau H$, with $3K=J$. Thus the isotropic factor is exactly $1/3$.

### Absorption and the diamond threshold

Put $x=\Delta\tau/\mu>0$. For constant source $S$, each update has the form $I_{\rm out}=S+T(x)(I_{\rm in}-S)$.

| Scheme | $T(x)$ | Unit input, $S=0$, $\mu=1/4$, $\Delta\tau=3/4$ |
| --- | --- | ---: |
| Diamond difference | $(2-x)/(2+x)$ | $-1/5$ |
| Step upwind | $1/(1+x)$ | $1/4$ |
| Beer–Lambert | $e^{-x}$ | $e^{-3}$ |

Diamond difference matches $1-x+x^2/2$ through second order. For $I_{\rm in}>0$ and $S=0$ its output is zero at $x=2$ and strictly negative above it. Fifteen pure-absorber records cross that threshold. Step upwind gives a strictly positive output for every finite $x>0$ with positive input and nonnegative source. With zero source it also strictly attenuates.

The continuous transmission is positive and strictly decreasing since its derivative is $-e^{-x}$. For 160 cells the verifier additionally separates consecutive transmissions by rational bounds. At cumulative path $X>0$, set $k=\lceil X\rceil$. The order 13 and 14 alternating sums for $e^{-X/k}$ bracket it on $0<X/k\le1$. Raising both positive endpoints to $k$ bounds $e^{-X}$. Each interval lies strictly below the previous one and below the discrete step transmission. The largest path is 29.

## Native verification

The [C11 engine](native/README.md) checks 1,027 six-cell sweeps and 6,162 enclosures per implementation. Each SIMD result must equal the complete scalar output byte for byte. Independent local balances check scalar as well. Python streams all 7,189 cases through a rational verifier. The benchmark reports median times and speedups relative to scalar for the two workloads separately.

[Apache License 2.0](LICENSE)
