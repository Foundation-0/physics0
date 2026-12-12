# Equations and interfaces

## Record stream

Each line is ASCII with a final LF. Separate fields by one space. Encode
numbers as reduced signed numerator and positive denominator, even for
integers such as `0/1`. No leading zeros, plus signs or negative zero are
permitted. Each magnitude is at most 2⁶³ − 1. The Python physics routines
can also evaluate larger fractions in memory.

```text
S g m d q rho2 p2 u2 T2_over_T1 Mn2_sq M1_sq M2_sq tan_turn astar_sq
X g m d q rho2 p2 u2 T2_over_T1 Mn2_sq M1_sq M2_sq tan_turn astar_sq
I g M T0_over_T area_sq
```

The first two lines describe compression and the designated expansion
counterexample. The last describes isentropic flow. For example, these
commands regenerate the grid and independently check one normal shock.

```sh
make
python3 -I -B src/certificates.py --generate > build/jumps.txt
cmp data/jumps.txt build/jumps.txt
echo 'S 7/5 2/1 0/1 0/1 8/3 45/14 3/4 27/16 1/3 4/1 1/3 0/1 3/2' > build/one.txt
python3 -I -B src/certificates.py --stdin < build/one.txt
build/verify < build/one.txt
```

Both stream checkers require a nonempty input and reject the first bad
record. The C program prints the record count on success. Its diagnostic
`--batch` mode emits a 1 or 0 per line and continues after malformed input.
In that mode inspect the individual flags for validity. Running the Python
checker without arguments also checks the bundled grid for missing, extra
or reordered lines.

## Shock frame

Use upstream density and sound speed equal to one, so pressure is
$p_1=1/g$ with $g=\gamma$. Let $m$ be upstream normal Mach, $d$ the signed
front speed in sound-speed units and $q\ge0$ the upstream tangential to
normal velocity ratio. The normal lab velocities are $d+m$ and $u_2$.
Write $w=u_2-d$, $v=mq$, $r=\rho_2$, $P=gp_2$, $T=P/r$ and $x=m^2$.
The tangential speed $v$ is unchanged.

The generator uses the critical speed from normal stagnation enthalpy and
solves for $w$ before recovering density and pressure. The verifiers check
the following relations, including both forms of the Prandtl product.

$$
mw=a_*^2=\frac{2+(g-1)x}{g+1},\quad
r=\frac{(g+1)x}{(g-1)x+2},\quad
P=1+\frac{2g(x-1)}{g+1}.
$$

$$
M_{2n}^2=\frac{w^2}{T}=\frac{(g-1)x+2}{2gx-(g-1)},\quad
P=\frac{(g+1)r-(g-1)}{(g+1)-(g-1)r}.
$$

The last equation is the Hugoniot adiabat. Its denominator is positive
because $r<(g+1)/(g-1)$. For compression, $m>1$ and $0<M_{2n}^2<1$.
The acoustic characteristic with speed $u_n-a$ changes sign from positive
to negative in the front frame. Both material velocities remain positive.
The total squared Mach numbers and the tangent of the turn are

$$
M_1^2=x+v^2,\qquad M_2^2=(w^2+v^2)/T,\qquad
\tan\theta=\frac{v(m-w)}{mw+v^2}.
$$

Python reconstructs the downstream tangent from the reported turn.
It checks continuity of $\rho u_n$, $p+\rho u_n^2$, $\rho u_n v$ and
$g p/[(g-1)\rho]+(u_n^2+v^2)/2$ in the shock frame. It also evaluates
the moving-front momentum and energy fluxes $F(U)-dU$ in the lab frame.
C obtains $w=m/r$ from mass balance, checks the signed lab velocity and
uses positive cross products for the other identities. It implements
checked 1,024-bit naturals in 32-bit limbs. Overflow invalidates a comparison.

For reduced $g=a/b$, the sign of the entropy change is the sign of
$P^b-r^a$. In the expansion record, $g=7/5$, $m=1/2$, $r=2/7$,
$p_2=5/56$ and $w=7/4$. Thus $p_2^5\rho_1^7<p_1^5\rho_2^7$ and the
normal sonic crossing runs backwards. Retagging this record as a
compression must fail.

## Choking

Set $x=M^2>0$, $k=(g+1)/(g-1)$ and $y=(x+k-1)/k$. For $g$ equal to
5/3, 7/5 and 2 the corresponding integer $k$ is 4, 6 and 3.
Then $T_0/T=1+(g-1)x/2$ and $(A/A_*)^2=y^k/x$. The identity

$$
x\left[(A/A_*)^2-1\right]=(y-1)^2
\sum_{j=0}^{k-2}(k-1-j)y^j
$$

has strictly positive sum. Equality occurs precisely at $y=1$, or $M=1$.
Python checks the factored expression and C checks the direct power law.

## Boundary balance and propagation

Let $H$ denote one flux shared by the cells on its two sides. Summing the
update $U'_j=U_j-\lambda(H_{j+1/2}-H_{j-1/2})$ cancels every interior
face, leaving $\lambda(H_{\rm left}-H_{\rm right})$ as the change in
the sum. Periodic faces coincide and zero-flux endpoints both vanish.

At one positive Burgers step from $L$ to $R$, $L>R\ge0$, dividing the
conservative flux drop $(L^2-R^2)/2$ by the height $L-R$ gives
$(L+R)/2$. The advective difference uses $R(L-R)$ and gives $R$ for
that step. At $R=0$ every advective update on this profile vanishes, so
the discontinuity stays pinned. The one-step quotient for general $R$
makes no claim about later evolution of a smeared front.

The floating-point contrast starts with $u_j=1+(17j\bmod31)/32$ for
$0\le j<64$. Each periodic face carries $u_j^2/2$ and $\lambda=1/4$.
Binary32 rounds the flux, the difference and the updated value. A final
integer sum in units of $2^{-23}$ measures changes in the stored fields
without any error from floating-point reduction.

## Fixed-point kernel

```text
build/flux ISA MODEL BOUNDARY N STEPS [REPEATS]
```

Choose `auto` or an ISA from `build/flux list`, then `burgers` or `euler`
and `periodic` or `zero`. Automatic dispatch selects the widest available
path. Both N and STEPS range from 1 through 2²⁰. REPEATS defaults to one
and can reach 100. Each repeat resets the same input. Multiple repeats
report CPU seconds for each evolution to standard error. Use sufficiently
large workloads for a nonzero clock interval.

Standard input and output contain exactly N native-endian signed 64-bit
integers per component, with all cells of one component contiguous.
Burgers has one component. Euler stores density, momentum and total energy
in that order. Invalid input or any out-of-domain step fails without a
solution. This example evolves a three-cell Burgers profile.

```sh
python3 -I -B -c 'from array import array; import sys; array("q",[65536,0,-65536]).tofile(sys.stdout.buffer)' > build/in.bin
build/flux auto burgers periodic 3 1 < build/in.bin > build/out.bin
od -An -td8 build/out.bin
```

Take $Q=65536$, $\lambda=1/8$ and global signal speed 4. In stored
units, use mathematical floor for every indicated division.

* Burgers admits $|u|\le4Q$ and uses $F=\lfloor u^2/(2Q)\rfloor$.
* Euler uses $g=2$ and $U=(r,m,E)$, where $m$ here means momentum.
  Require $Q\le r\le2Q$, $|m|\le r$, $0<E\le2Q$ and $2rE>m^2$.
  These imply physical speed at most 1 and sound speed at most 2.
  Form $v=\lfloor mQ/r\rfloor$ and $K=\lfloor mv/(2Q)\rfloor$.
  The component flux is $(m,E+K,\lfloor(2E-K)v/Q\rfloor)$.

The integer transfer from left to right is

$$
D=\left\lfloor\frac{F_L+F_R+4(U_L-U_R)}{16}\right\rfloor.
$$

Each cell adds the incoming transfer and subtracts the outgoing one.
The solver validates states before the first step and after every step.
The largest component sum is bounded in magnitude by $2^{20}4Q=2^{38}$.
The scalar path uses signed division with remainder correction. The SIMD
paths widen signed 32-bit factors to 64-bit products. For Euler velocity
they use three integer Newton iterations and then check the remainder
against zero and the density. This recovers the floor quotient even for
negative momenta. The implementation gives the reciprocal error bound
in [flux_vec.h](../csrc/flux_vec.h). Scalar tails cover partial vectors.

## Fault coverage

The [mutation test](../tests/test_mutations.py) compiles one changed
arithmetic operator at a time in selected Python functions. It checks
193 shock and nozzle mutations, 25 rational flux and front-speed mutations
and 21 integer flux mutations. Known answers and rejection cases must
pass before mutation. A compilation error fails the suite.

The [record test](../tests/test_records.py) changes each numerical field
of every grid record once, yielding 5,365 canonical alterations. Another
106 cases target physical bounds, tags, integer limits and malformed
encodings. Valid records bracket the corrupt batch to test parser recovery.
Separate stream checks cover empty input and a missing final LF.
