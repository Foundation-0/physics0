# Phase certificates

The 154 rows in **data/phase.jsonl** cover ten van der Waals isotherms, 48 local
Gibbs models of a first-order transition and 96 quartic Landau models. All
numbers are canonical rational strings. The verifier checks the grid and each
identity without calling the generator.

## Maxwell construction

Use reduced variables and measure molar energy in units of $P_c V_c$.
At fixed $t$, add the imposed pressure term to the Helmholtz potential.

$$
G(v;p,t)=-\frac83 t\log(3v-1)-\frac3v+pv,\qquad
G_v=p-p_{\rm EOS}(v,t).
$$

Any common term depending only on $t$ drops out of differences. At two
stationary volumes $\ell<g$, the Gibbs gap satisfies

$$
D(p,t)=G(g;p,t)-G(\ell;p,t)
      =p(g-\ell)+\frac3\ell-\frac3g-\frac83t\log\frac{3g-1}{3\ell-1}
      =\int_\ell^g (p-p_{\rm EOS})\,dv .
$$

Thus $D=0$ gives equal signed areas and a common tangent of slope $-p$ to
the Helmholtz curve. The exact zero is specified by a bracket and uniqueness.
The bracket endpoints have **strictly opposite** signs.

1. The generator bisects an integer cubic in volume and searches in pressure
   using a fixed-point continued fraction. Its approximations only propose
   cells. The verifier substitutes both ends of each cell in the rational EOS.
   The two pressures are adjacent multiples of $2^{-40}$. Each of their
   liquid and gas volume cells has width $2^{-80}$.
2. For each phase let $[a,d]$ span both of its volume cells. The verifier proves
   $6/a^3 < 24t/(3d-1)^2$, so $p_{\rm EOS}$ decreases throughout the interval.
   The downward crossings at both pressures give unique smooth stable roots
   for all intermediate pressures. Between them there must be an upward
   crossing. Clearing the EOS gives a cubic, exhausting all roots.
   Since $G$ diverges at both ends of $1/3<v<\infty$ for $p,t>0$, the outer
   stationary points are the only candidates for the global minimum.
3. To bound the logarithm write its argument as $2^k y$ with $1\le y\le2$.
   Use the following bounds for both $y$ and 2, with $z=(y-1)/(y+1)$.

$$
0\le\log y-2\sum_{j=0}^{23}\frac{z^{2j+1}}{2j+1}
\le\frac{2z^{49}}{49(1-z^2)} .
$$

The upper error follows by replacing every remaining denominator by 49
and summing the geometric series. For $\ell\in[a,b]$, $g\in[c,d]$, the
algebraic part of $D$ has its minimum at $(b,c)$ and maximum at $(a,d)$.
Bound the subtracted logarithm separately at the opposite corners. The
upper bound on $D$ at the lower pressure is negative. Its lower bound at
the upper pressure is positive. Stationarity gives $\partial_p D=g-\ell>0$,
so exactly one pressure in the cell gives equal minima. For fixed $0<t<1$
the spinodal temperature rises to a single maximum and falls, so the
isotherm has exactly two turning points. The positive pressures admitting
three distinct physical roots form a single interval between the extrema,
restricted to $p>0$. The same positive derivative throughout this interval
precludes another coexistence pressure.

## Coexistence slope

Stationarity also removes the volume derivatives from $\partial_t D$.
On $D=0$, with entropy measured in units of $P_c V_c/T_c$,

$$
\Delta s=-\partial_t D=\frac83\log\frac{3g-1}{3\ell-1}>0,\qquad
\frac{dp}{dt}=\frac{\Delta s}{g-\ell}=\frac{L}{t(g-\ell)},\qquad L=t\Delta s.
$$

The verifier bounds $\Delta s$, $L$ and the slope over the two volume
intervals using monotonicity and positive denominators, then checks tight
outward rounding to multiples of $2^{-32}$. For example, at $t=9/10$,

$$
711382211035 < 2^{40}p < 711382211036,\qquad
13188914727 < 2^{32}\frac{dp}{dt} < 13188914728 .
$$

The separate Clapeyron rows use two local Gibbs surfaces with increments
$x=T-T_0$, $y=P-P_0$ and
$G_i=U_i+P_0V_i-T_0 S_i-S_i x+V_i y-(x^2+y^2)/2$.
The constant terms vanish. Along $y=mx$ the linear terms coincide, giving
$m\Delta V=\Delta S$. The enthalpy difference independently gives
$L=\Delta(U+P_0 V)=T_0\Delta S$. Each row checks all these equalities and
$L>0$ exactly.

## Quartic common tangent and scaling

Write $\tau=T_c-T>0$ and $F=-a\tau\phi^2/2+b\phi^4/4$ with $a,b>0$.
For $m^2=a\tau/b$, the verifier compares all polynomial coefficients in

$$
4(F-F_{\min})=b(\phi^2-m^2)^2,\qquad
F_{\min}=-a^2\tau^2/(4b).
$$

The two wells at $\pm m$ therefore share a horizontal supporting tangent.
Their curvature is $2a\tau$. At the same temperature distance above $T_c$
the curvature at zero is $a\tau$. The inverse curvature scales as
$\tau^{-1}$ and the critical field is $F'=b\phi^3$. The minimum energy is
quadratic in $\tau$ below the transition and zero above, giving a finite
heat-capacity jump. Matching the degrees of $F_{\min}$, $m^2$, inverse susceptibility and
critical field gives $2-\alpha=2$, $2\beta=1$, $\gamma=1$ and $\delta=3$.
Thus $(\alpha,\beta,\gamma,\delta)=(0,1/2,1,3)$.
Each row checks the scaling under $\tau\mapsto\tau/4$, $m\mapsto m/2$ and
the identities $\alpha+2\beta+\gamma=2$, $\gamma=\beta(\delta-1)$.

## Ehrenfest jumps

Use a smooth background Gibbs potential of volume $V>0$ at the reference
point. Add the minimized quartic with $T_c(P)=T_c+c(P-P_0)$, $c\ne0$.
The ordered branch differs from the disordered continuation by
$-K(T-T_c(P))^2/2$, where $K=a^2/(2b)>0$. The difference and both first
derivatives vanish on the transition line. With jumps defined as ordered
minus disordered, the second derivatives give

$$
\Delta C_P=T_cK,\qquad V\Delta\alpha_P=cK,\qquad
V\Delta\kappa_T=c^2 K .
$$

Both Ehrenfest ratios $\Delta C_P/(T_c V\Delta\alpha_P)$ and
$\Delta\alpha_P/\Delta\kappa_T$ equal $1/c$. Hence
$\Delta C_P=T_c V(\Delta\alpha_P)^2/\Delta\kappa_T>0$.
The sign uses this branch convention and the positive compressibility jump.
A general continuous transition need not have finite jumps of that sign.
