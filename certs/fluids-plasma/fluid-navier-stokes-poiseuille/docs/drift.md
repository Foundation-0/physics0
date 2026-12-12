# Roundoff in work and divergence

Each experiment has a rational reference and two floating evaluations.
The generator rounds each operation to binary32 or binary64 and stores
the result as a big-endian hexadecimal word. The verifier uses no
floating arithmetic. It finds the exponent with integer bit lengths,
divides by the exact unit in the last place and rounds to the nearest
integer significand, breaking ties toward even. It handles a carry into
the next binade. All nonzero operands and results in these experiments
are normal. This arithmetic covers the recorded cases only.

## Channel work

Take a unit-length channel of height $H$ with fixed walls. Divide the
height into $n$ equal intervals of length $h$. In increasing sample order,
evaluate $u=ay(H-y)$ and $s=a(H-2y)$ with $a=G/(2\mu)$. Accumulate
$u$ and $s^2$ separately with composite Simpson weights
$1,4,2,4,\ldots,4,1$. Multiply each sum by $h/3$, then by $G$ and
$\mu$, respectively. Subtract the second result from the first.

Both integrands are quadratic, so the quadrature is exact over the
rationals. Work and dissipation both equal $G^2H^3/(12\mu)$.
In the first binary32 example the work word is `2c986187` and the
dissipation word is `2c986186`. Their gap is one unit in the last place.

| $1/H$ | $G$ | $\mu$ | $n$ | Binary32 residual | Binary64 residual |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4096 | 5 | 7 | 16 | $2^{-61}$ | $2^{-90}$ |
| 65536 | 9 | 5 | 64 | $-2^{-70}$ | $-3\cdot2^{-100}$ |

## MAC correction

Use a periodic grid with $a=1/h_x$, $b=1/h_y$ and wrap indices before
evaluating the following vertex stream function and cell pressure.

$$
\psi_{ij}=(1+3i-2j+ij)/7,\qquad
p_{ij}=(4i^2-(j+1)i+2j^2)/13 .
$$

Here the two slots at $(i,j)$ index the west and south faces of that
cell. This shifts each component by one slot from the east and north
storage used in [the projection records](mac.md). Let $\Delta^+$ and
$\Delta^-$ denote unscaled forward and backward differences. Form

$$
s=(b\Delta_y^+\psi,-a\Delta_x^+\psi),\quad
Gp=(a\Delta_x^-p,b\Delta_y^-p),\quad w=s+Gp .
$$

The mixed forward differences commute, so $Ds=0$ for
$D(u,v)=a\Delta_x^+u+b\Delta_y^+v$. The exact pressure correction is
known in advance. The verifier evaluates stream differences analytically
including the periodic seam, checks orthogonality and accumulates exact
flux from each face into its two incident cells.

For the floating experiment, round $w$ and $p$ separately. Difference
the rounded pressure, scale, subtract from the rounded face values, then
apply $D$. Round at each operation. This isolates error in representing
the data and applying the correction. There is no iterative solver or
stopping tolerance. The data store every signed divergence in row order
with $i$ varying fastest. The table gives the maximum absolute divergence.

| Grid | $(a,b)$ | Exact | Binary32 | Binary64 |
| --- | --- | ---: | ---: | ---: |
| 4 × 3 | (4096, 1) | 0 | 4.5712890625 | 8.51469 × 10⁻⁹ |
| 3 × 5 | (1, 65536) | 0 | 621.71875 | 2.31607 × 10⁻⁶ |

A large inverse spacing amplifies the pressure difference during the
correction and the face difference during the divergence evaluation.
These are absolute residuals for the stated scales and operation order.
