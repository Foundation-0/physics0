# Exact van der Waals phase certificates

This repository verifies the van der Waals critical point, corresponding states,
local stability and phase coexistence. Polynomial identities establish the
parameter-independent results. Rational grids test their numerical evaluation.
The Maxwell certificates enclose unique real roots with rational endpoints.

## Reproduce

Run `make check` with Python 3.10 or newer, make, `sha256sum` and a C11
compiler supporting target attributes, AddressSanitizer and UndefinedBehaviorSanitizer.
Python uses only the standard library. The check runs offline with
`OMP_NUM_THREADS=1`.

1. Check [SHA256SUMS](SHA256SUMS) and regenerate all six JSONL files in
   memory for byte comparison. `make regenerate` rewrites them and the manifest.
2. Run [verify.py](verify.py) under `-I -B`, `-I -O -B` and `-I -B -W error`.
   Neither verifier imports generator code. They check grid order, coverage,
   canonical fractions and every claimed value. Fault tests change each numeric
   field separately, bypassing the file digests.
3. Build and run the [independent C11 verifier](native/README.md) under
   both sanitizers. Then time the optimized build. Runtime CPU detection
   selects the available x86 kernels. Every enabled engine must agree bit
   for bit with a separate reference on 125,294 valid and 125,294 corrupted
   cases. `make bench` repeats the native checks and timing.

| Table | Rows | Checks |
|---|---:|---|
| [critical](data/critical.jsonl) | 1,331 | Critical derivatives, $Z_c$, Boyle and inversion temperatures |
| [reduced](data/reduced.jsonl) | 616 | 819,896 dimensional equations across the critical table |
| [spinodal](data/spinodal.jsonl) | 212 | Curve, extrema, cubic and 636 mechanical probes |
| [wall](data/wall.jsonl) | 63 | Left and right pressures approaching the pole |
| [binary32](data/binary32.jsonl) | 8 | Operation-by-operation rounding and sign errors |
| [phase](data/phase.jsonl) | 154 | 10 Maxwell brackets, 48 Clapeyron examples, 96 Landau and Ehrenfest cases |

## Critical point and reduction

Take $a,b,R,T>0$ and molar volume $V>b$. For $P=RT/(V-b)-a/V^2$,
stationarity requires $RT=2a(V-b)^2/V^3$. On this locus,

$$
P_{VV}=\frac{2a(3b-V)}{V^4(V-b)},\qquad
(V_c,T_c,P_c)=\left(3b,\frac{8a}{27bR},\frac{a}{27b^2}\right).
$$

The simultaneous zero of $P_V,P_{VV}$ is unique. Both terms contribute to
the third derivative,

$$
P_{VVV,c}=-\frac{6RT_c}{(V_c-b)^4}+\frac{24a}{V_c^5}
=\left(-\frac19+\frac8{81}\right)\frac{a}{b^5}
=-\frac{a}{81b^5}<0 .
$$

Consequently $Z_c=P_cV_c/(RT_c)=3/8$. Write $p=P/P_c$, $v=V/V_c$,
$t=T/T_c$. Substitution eliminates all three gas parameters,

$$
(p+3/v^2)(3v-1)=8t,\qquad
p(v,1)-1=-\frac{3(v-1)^3}{v^2(3v-1)} .
$$

[Symbolic verification](symbolic.py) differentiates sparse integer polynomials
by the quotient rule and checks zero cross-products. For strict inequalities,
positive variables parametrize the domain and coefficients certify the sign.
Let $Q(N,D)$ contain each distinct fraction $i/j$ with $1\le i\le N$,
$1\le j\le D$. The independent numerical check uses every
$(a,b,R)\in Q(4,4)^3$, every $v\in Q(12,8)$ above $1/3$ and every
$t\in Q(4,4)$. It clears denominators in $(PV^2+a)(V-b)-RTV^2$ after
restoring dimensional units.

At density $\rho=1/V$, the linear coefficient of
$Z=(1-b\rho)^{-1}-a\rho/(RT)$ is $B_2=b-a/(RT)$. Its zero is
$T_B=a/(bR)=27T_c/8$. For finite positive $C_P$ and nonzero $P_V$,
[Joule–Thomson inversion](https://interaktiv.chemie.uni-mainz.de/vpcgp/jt-man.en.html)
requires $TP_T+VP_V=0$. Thus

$$
T_i=2T_B(1-b\rho)^2,\qquad P_i=a\rho(2-3b\rho)/b.
$$

The dilute zero-pressure limit is $2T_B=27T_c/4$. The dense zero at
$V=3b/2$ gives $3T_c/4$.

## Local stability and obstructions

For $v>1/3$ the spinodal is

$$
t_s=\frac{(3v-1)^2}{4v^3},\qquad p_s=\frac{3v-2}{v^3},\qquad
p_v=\frac{24(t_s-t)}{(3v-1)^2}.
$$

- $1-t_s=(v-1)^2(4v-1)/(4v^3)$ gives the unique maximum $t_s(1)=1$.
  Also $p_s(1)=1$ and $p_s'=6(1-v)/v^4$. The tensile interval is
  $1/3<v<2/3$. Its pressure infimum is $-27$ at the open left limit.
  At $v=1/2$ the value $-4$ lies on the rising branch. The zero-pressure
  liquid spinodal occurs at $v=2/3$, $t_s=27/32$.
- The reduced compressibility $P_c\kappa_T=-1/(v p_v)$ diverges on the
  spinodal. Below it $p_v>0$ and $\kappa_T<0$, excluding a stable
  homogeneous phase. Positive compressibility alone only proves local
  mechanical stability. The data mark the singular response with `null`.
- With $a=0$ and $b\ge0$, $P_V=-RT/(V-b)^2<0$ everywhere in the
  physical domain. This excludes criticality for the repulsive law,
  including the ideal gas. The verifier tests 15,972 cases.
- For $h=v-1/3>0$, $p>8t/(3h)-27$ proves divergence at fixed $t>0$.
  For $0<v<1/3$ both pressure terms are negative. The continuation below
  the wall is unphysical. The verifier rejects both poles $v=0,1/3$.

## Coexistence and response jumps

[Phase proofs](PHASE.md) derive the [Maxwell equal-area condition](https://farside.ph.utexas.edu/teaching/sm1/Thermalhtml/node123.html)
from the Gibbs difference. A rational logarithm remainder bounds the
difference with opposite signs at pressures separated by $2^{-40}$.
The two stable volumes give $\partial_p\Delta g=v_g-v_\ell>0$.
This certifies exactly one pressure with $\Delta g=0$ in each interval.
The verifier also encloses the latent heat and the coexistence slope
$dP/dT=\Delta S/\Delta V=L/(T\Delta V)$.

The quartic free energy gives $(\alpha,\beta,\gamma,\delta)=(0,1/2,1,3)$,
$\alpha+2\beta+\gamma=2$ and $\gamma=\beta(\delta-1)$.
For the pressure-coupled quartic, the ordered-minus-disordered jumps obey
the [Ehrenfest equations](https://www2.ph.ed.ac.uk/~gja/thermo/course_notes/topic16.pdf).
Here $\Delta\kappa_T>0$ and $\Delta\alpha_P\ne0$ imply
$\Delta C_P=T_c V(\Delta\alpha_P)^2/\Delta\kappa_T>0$.

## Binary32 cancellation

At $v=1001/1000$, $t=1$, round the input and every operation to nearest,
ties to even. The table gives the pressure shift $p-1$.

| Evaluation | Shift |
|---|---:|
| Exact cubic | $-3/2007008003$ |
| Direct $8/(3v-1)-3/(v\cdot v)-1$ | $-2^{-22}$ |
| Rearranged $(8/3)/(v-1/3)-3/(v\cdot v)-1$ | $+2^{-22}$ |

At $v=9999/10000$ the direct pressure shift and the direct derivative
both have the wrong sign. The factored shift keeps the correct sign in
all eight cases. The generator rounds via binary32 packing. The verifier
replays each operation using exact ratios and integer rounding.

[Apache-2.0](LICENSE)
