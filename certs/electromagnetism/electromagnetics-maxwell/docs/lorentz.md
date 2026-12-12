# Rational Lorentz certificates

## Conventions

The coordinates are $(ct,x,y,z)$ and $\eta=\operatorname{diag}(1,-1,-1,-1)$.
The stored antisymmetric array uses contravariant components
$F^{0i}=-E_i/c$ and $F^{ij}=-\epsilon_{ijk}B_k$. Lowering both indices
gives $\eta F\eta$. Using upper indices gives the congruence
$F'=\Lambda F\Lambda^\mathsf{T}$ directly. The checker requires
$\Lambda^\mathsf{T}\eta\Lambda=\eta$, $\det\Lambda=1$ and
$\Lambda^0{}_0\ge1$.

A rational parameter $t=\tanh(\chi/2)$ with $|t|<1$ gives

$$
\beta=\frac{2t}{1+t^2},\qquad
\gamma=\frac{1+t^2}{1-t^2},\qquad
\gamma^2(1-\beta^2)=1.
$$

The rapidity $\chi$ itself need not be rational. For a dimensionless velocity
vector $u=v/c$, the pure boost has mixed entries $-\gamma u_i$, time entry
$\gamma$, and spatial block
$I+\gamma^2 uu^\mathsf{T}/(\gamma+1)$. Given $u$ directly, the code
checks both integer square roots in $\gamma^2=1/(1-u\cdot u)$ by squaring
the resulting fraction. A spatial rotation uses the rational cosine and
sine $(1-t^2)/(1+t^2),2t/(1+t^2)$ with $t=\tan(\theta/2)$.

## Why the invariants survive composition

In this convention the metric contraction and Pfaffian give

$$
I_1=-\frac{c^2}{2}\sum_{\mu,\nu}F^{\mu\nu}F_{\mu\nu}
   =E\cdot E-c^2 B\cdot B,\qquad
I_2=c\,\operatorname{Pf}(F)=E\cdot B.
$$

Metric preservation cancels the two pairs of transformation factors in
the contraction. Congruence multiplies the Pfaffian by the determinant,
so a spatial reflection would reverse the sign of $I_2$. Products of proper
orthochronous transformations preserve all three matrix conditions.
Each witness checks both forms of the invariants at every step and
compares the final tensor with the result of a single composite transform.
Records store the composite matrix in row-major order.

A nonzero field with $I_1=I_2=0$ is null. The zero field has its own
classification. Equal electric and magnetic norms in units with $c=1$
can also occur with nonzero $I_2$, labelled `balanced` here. The sign of
$I_1$ distinguishes electric-like and magnetic-like fields. A nonzero
$I_2$ rules out either pure field.

## Reduction witnesses

For $I_2=0$ and $I_1\ne 0$, choose

$$
u = \frac{c E\times B}{\max(E\cdot E,c^2 B\cdot B)}.
$$

This velocity is perpendicular to both fields and has norm below one.
The transformed fields simplify to $\gamma(E+c u\times B)$ and
$\gamma(B-u\times E/c)$. The vector triple product makes the second
vanish in the electric-like case and the first vanish in the magnetic-like
case. Both examples use $c=2$.

| $E$ | $B$ | $I_1$ | $\gamma$ | $E'$ | $B'$ |
|---|---|---:|---:|---|---|
| $(3,4,0)$ | $(0,0,2)$ | $9$ | $5/3$ | $(9/5,12/5,0)$ | $(0,0,0)$ |
| $(0,0,6)$ | $(3,4,0)$ | $-64$ | $5/4$ | $(0,0,0)$ | $(12/5,16/5,0)$ |

The perpendicular boost can have irrational $\gamma$ even for rational
fields. For $c=1$, $E=(2,0,0)$ and $B=(0,1,0)$ it requires $2/\sqrt3$.
`reduce_frame` rejects such a boost. It does not search for other frames.

## Complete cancellation in binary64

Set $c=1$, $E_y=65537/512$, $B_z=-65535/512$ with all other components
zero. These inputs are exactly representable and $I_1=1$. A boost along
$x$ with $t=999999/1000000$ gives
$\gamma=1999998000001/1999999$. The transformed components satisfy

$$
E'_y-B'_z=511999744,\qquad E'_y+B'_z=1/511999744.
$$

Their product still gives $1$. Rounding just the final components to
binary64 gives $255999872$ and $-255999872$, so the difference of
squares is zero. The witness also computes both components using
binary64 products with rounded $\gamma$ and $\gamma\beta$. This gives
the same loss. The effect depends on the input fields and precision.
