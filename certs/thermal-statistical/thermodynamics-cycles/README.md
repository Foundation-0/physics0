# Thermodynamic cycle certificates

An engine takes 1,000 units of heat from a reservoir at 600 K, rejects 400 at
300 K and delivers 600 units of work. Its energy balance closes. Its entropy
generation is **−1/3**, so its claimed efficiency of 3/5 exceeds the Carnot
limit of 1/2. Record 3 in [the corpus](data/certificates.jsonl) verifies this
obstruction exactly.

This repository checks two-reservoir cycles, exergy losses, local thermodynamic
stability and two-current transport. It also implements a conservative
two-field stencil in C11. Python uses integers and `fractions.Fraction`.
A separate C implementation checks the rational identities by cross
multiplication. Neither calculation uses floating-point tolerances.

## Run

Use Python 3.10 or newer, a C11 compiler, Make and `sha256sum` on Linux.
The build uses shared libraries and the Python standard library. It runs
offline and single-threaded with `OMP_NUM_THREADS=1` and `WEIGHTS=0`.

```sh
make check        # build, verify, test in three modes and check hashes
make verify       # replay the 100 records in Python and C
make contrast     # reproduce the wrong binary64 signs
make mutations    # run the Python and compiled C mutations
make corrupt      # test the record reader and native balance checker
make bench        # time the same six steps on each available path
make sanitize     # optional address and undefined-behavior checks
```

`make check` runs the tests with `python3 -I -B`, `python3 -I -O -B` and
`python3 -I -B -W error`. The native build uses
`-O3 -std=c11 -Wall -Wextra -Werror -pedantic`. `SHA256SUMS` covers every
tracked file except the manifest itself. `make clean` removes build products.

## Reading a certificate

Each line contains `kind`, `inputs` and `certificate`. Acceptance means the
calculations **and the stated classification** agree. An honest obstruction
passes. Relabeling that obstruction as a working engine fails. A first-law
imbalance fails before an efficiency is assigned.

| Family | Records | Classifications |
|---|---:|---|
| Cycles and flow devices | 37 | 6 reversible, 26 irreversible, 5 obstructions |
| Fluids and mixtures | 32 | 15 stable, 7 unstable, 8 spinodal, 2 critical |
| Transport | 31 | 16 positive definite, 3 singular semidefinite, 7 negative production, 5 reciprocity violations |

The default verifier requires the complete ordered corpus. Use `--check` for
a nonempty file of your own. This example uses the libraries built by `make`.

```sh
python3 -I -B - <<'PY' > build/engine.jsonl
import sys
from fractions import Fraction as Q
from pathlib import Path
sys.path.insert(0, str(Path.cwd()))
from certify import encode, record

inputs = dict(th=Q(600), tc=Q(300), t0=Q(290), qh=Q(10), qc=Q(6), work=Q(4))
sys.stdout.buffer.write(encode(record("engine", inputs)))
PY
python3 -I -B certify.py --native --check build/engine.jsonl
python3 -I -B certify.py --emit | cmp - data/certificates.jsonl
```

The wire format is compact ASCII JSON with sorted keys and a final LF on each
line. Numeric strings are reduced fractions such as `"-2/3"` or integers such
as `"7"`. The reader enforces 16,384 bytes per line and 128 digits per part
of an input rational. It recomputes every field and compares canonical bytes.
That comparison catches duplicate keys, extra fields and alternate encodings.

The optional `--native` pass receives the original field strings after schema
validation. C parses up to 128 digits per numerator or denominator, including
derived fields. Its base-$10^9$ arithmetic permits up to 1,152 digits per
unreduced intermediate component. Exceeding either bound fails verification.
Python alone can check larger derived values within the line limit.

## Heat, work and exergy

All temperatures are absolute. Heat and work entries are positive magnitudes,
with zero rejection allowed for a claimed engine. For an engine the checks are

$$
W=Q_H-Q_C,\qquad S_{\rm gen}=-\sum_i Q_i/T_i=Q_C/T_C-Q_H/T_H,
\qquad \eta_C-\eta=T_C S_{\rm gen}/Q_H .
$$

The sum uses signed heat entering the device. For a refrigerator the signs
reverse and the COP gap is $T_H T_C S_{\rm gen}/[(T_H-T_C)W]$.
Both multipliers are positive. The bound is attained exactly when total
entropy generation vanishes.

| Case | Efficiency or COP | Carnot limit | $S_{\rm gen}$ |
|---|---:|---:|---:|
| Carnot, 600 K and 300 K | 1/2 | 1/2 | 0 |
| Refrigerator, 300 K and 250 K, work 150 | 10/3 | 5 | 1/6 |
| Otto, volume ratio 8, $\gamma=5/3$ | 3/4 | 4/5 | 3/40 |
| Brayton, pressure ratio 32, $\gamma=5/3$ | 3/4 | 4/5 | 1/8 |
| Recuperated Brayton, full recovery | 29/45 | 4/5 | 343/288 |
| Stirling and Ericsson, full recovery | 1/2 | 1/2 | 0 |

The gas cycles assume constant heat capacities and isentropic compression and
expansion. For $\gamma=p/q$ in $\{5/3,7/5,4/3\}$, the temperature multiplier
is $r^{(p-q)/q}$ for Otto and $r^{(p-q)/p}$ for Brayton. Python extracts exact
integer roots from the numerator and denominator. C checks the corresponding
integer powers. Irrational multipliers are rejected. Stirling and Ericsson
take a rational isothermal entropy swing directly. Regeneration removes the
same recovered heat from both external heat exchanges.

The [lost-work balance](https://web.mit.edu/16.unified/www/SPRING/propulsion/notes/node49.html)
compares the exergy drop with $T_0 S_{\rm gen}$. At $T_0=300$, transferring
1,200 units of heat from 600 K to 300 K destroys 600 units of exergy. The
throttle and mixer examples with $S_{\rm gen}=1/4$ each destroy 75. Negative
values on an obstruction are signed residuals. The steady adiabatic flow
checks take enthalpies and entropies as supplied, neglect kinetic and potential
energy changes and assume no shaft work. They cannot establish that a fluid
realizes those stream properties.

## Stability and response

At fixed amount, write $p_V=(\partial p/\partial V)_T$ and
$p_T=(\partial p/\partial T)_V$. With $a=T/C_V$ the energy Hessian is

$$
H_U=\begin{pmatrix}a&-a p_T\\-a p_T&-p_V+a p_T^2\end{pmatrix},
\qquad \det H_U=-a p_V .
$$

For positive $C_V$, strict stability requires $p_V<0$ and gives a finite
positive isothermal compressibility. The Schur complements are $-p_V$ and
$T/C_p$. At a spinodal the Hessian is semidefinite and the isothermal
compressibility diverges. For stable states the checks include the four
Maxwell relations, the signed inverse relation to the Gibbs Hessian,
$C_p>C_V>0$, $\kappa_T>\kappa_S>0$ and $C_p/C_V=\kappa_T/\kappa_S$.
The ideal gas also satisfies Mayer's $C_p-C_V=R$.

Reduced van der Waals pressure is $8T/(3v-1)-3/v^2$ for $v>1/3$.
C verifies the pressure derivatives by differentiating the polynomial
obtained after clearing denominators. At $v=1$ and $C_V=4$ the corpus gives

| $T$ | $p_V$ | $\det H_U$ | Evidence |
|---:|---:|---:|---|
| 9/10 | 3/5 | −27/200 | Direction $(4,1)$ has curvature −3/5 |
| 1 | 0 | 0 | $p=1$, $p_{VV}=0$, $p_{VVV}=-9$ |
| 6/5 | −6/5 | 9/25 | $C_p=20$, $\kappa_T=5/6$, $\kappa_S=1/6$ |

For a binary regular solution the amount Hessian has a null direction from
extensivity. The fixed-amount composition curvature is
$RT/[x(1-x)]-2\omega$. The classification describes local stability.
It does not locate coexistence by a global free-energy construction.

## Reciprocal transport and rounding failures

The two forces are entropy-conjugate and have equal time-reversal parity.
The checker tests $L=L^\top$ at zero field or $L(B)=L^\top(-B)$ for a supplied
field pair. Only $H=(L+L^\top)/2$ contributes to
$\sigma=(LX)^\top X=X^\top H X$. The principal minors classify $H$.
An exact $LDL^\top$ factorization checks the quadratic form when the first
pivot permits it. Every indefinite or negative case supplies a rational force
with negative production, even when the submitted force gives zero.

In the symmetric, positive-definite heat and charge basis,
$k^2=L_{12}^2/(L_{11}L_{22})<1$ and
[$ZT$](https://arxiv.org/pdf/1311.5987#page=3) is $k^2/(1-k^2)$.
For $L_{11}=2,L_{22}=3,L_{12}=L_{21}=-5/3$ this gives $ZT=25/29$.
Singular and asymmetric matrices receive no finite $ZT$ claim.

`make contrast` uses binary64 only for diagnostics. For the fluid it sets
$v=1+10^{-7}$ and $T=(3v-1)^2/(4v^3)-10^{-16}$. For each symmetric matrix
set $L_{11}=a,L_{12}=b,L_{22}=(b^2+\delta)/a$ and $X=(-b,a)$.

| Quantity | Exact | Direct binary64, rounded for display |
|---|---:|---:|
| Fluid $p_V$ | 6/10000003000000225 | −8.882e−16 |
| $\det L$, $(a,b)=(11,7)$ | $10^{-16}$ | −7.105e−15 |
| $\sigma$, same matrix | $11\cdot10^{-16}$ | −7.816e−14 |
| $\det L$, $(a,b)=(7,15)$ | $-10^{-16}$ | +2.842e−14 |
| $\sigma$, same matrix | $-7\cdot10^{-16}$ | +1.990e−13 |

## Periodic heat and charge stencil

Each cell holds signed fixed-point deviations $(u,v)$. For a neighbor minus
the current cell, the incoming flux is

$$
A=\operatorname{trunc}[(\Delta u+\Delta v)/16],\quad
B=\operatorname{trunc}[(\Delta u-\Delta v)/32],\quad
F=(A+B,A-B).
$$

All four neighbors use the old grid. Before truncation the transport matrix
is $\frac1{32}\begin{pmatrix}3&1\\1&3\end{pmatrix}$. Truncation toward zero
makes each edge flux odd, so both totals are conserved. For the modes
$u+v$ and $u-v$, the effective edge weights are symmetric and lie in
$[0,1/8]$ and $[0,1/16]$. The remaining weight stays in the cell. Each mode
therefore undergoes doubly stochastic averaging. Convexity of the square
makes $S=-\sum(u^2+v^2)$ nondecreasing. This is a near-equilibrium quadratic
entropy. Small gradients can give zero flux even on a nonuniform grid.

The [C API](csrc/stencil.h) accepts at most $2^{22}$ cells with
$|u|+|v|\le 2^{20}-1$. Averaging preserves this bound. Fields fit in signed
32 bits and the sum of squares stays below $2^{62}$. `tc_verify` checks the
two global drifts and entropy gain. `tc_check_step` also verifies the local
mode balances. Runtime feature checks guard the vector paths on x86. Other
builds use scalar C. `-DTC_SCALAR_ONLY` disables vector entry points.

## Verification and timing

The 47 Python tests include 20 grid shapes over 12 steps. The Python oracle
visits each periodic edge once and updates both endpoints. C gathers four
fluxes per cell. All three native paths matched both fields bit for bit at
every step, including partial vectors and one-cell dimensions. The native
harness also ran 2,412 steps over 603 grids per build, checked both orientations
of the largest grid and ran 3,687 rational arithmetic checks.

| Adversarial suite | Detected | Tried |
|---|---:|---:|
| Python arithmetic operator substitutions | 265 | 265 |
| Compiled scalar kernel and verifier mutations | 16 | 16 |
| Distinct corrupt wire records | 2,374 | 2,374 |

Of the corruptions, 1,364 change a single calculated field or classification.
The C checker also rejects these alterations directly. Mutation tests retain
the original reference data and check the unmodified implementation first.

One single-threaded run used Python 3.14.8 and a 512 × 256 grid. Each time
is the median of five six-step rollouts after one warmup. Timings include
Python list allocation in the oracle and call overhead and range checks in
C. Native buffers are allocated before timing. Final grid comparisons and
balance checks occur outside the timed interval.

| Path | Median ms | Speedup over Python | Speedup over scalar |
|---|---:|---:|---:|
| Python | 875.797 | 1.00× | — |
| Scalar C11 | 3.128 | 279.98× | 1.00× |
| AVX2 | 1.023 | 856.46× | 3.06× |
| AVX-512F | 0.969 | 903.98× | 3.23× |

Peak process RSS was 67.56 MiB. Both drifts were zero and the exact entropy
gain was 5,658,573,815,568,694 in squared grid units. Timings depend on the
machine and build. The numerical checks have no speed threshold.

Released under the [MIT license](LICENSE).
