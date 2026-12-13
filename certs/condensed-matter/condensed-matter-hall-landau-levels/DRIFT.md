# Binary32 near a Hall plateau

Write $a=\sigma_{xx}$, $b=\sigma_{xy}$ and $d=a^2+b^2$. The exact inverse
has first row $(x,y)=(a/d,-b/d)$. Both $ax-by$ and $d(x^2+y^2)$ equal one.

The 84 rows in [drift.jsonl](data/drift.jsonl) store the two rational inputs
and seven unsigned binary32 bit patterns. Arithmetic rounds to nearest with
ties to even after **each** operation, including each multiplication. There
are no fused operations. Let $R$ denote this rounding and define
$N(u,v)=R(R(u^2)+R(v^2))$. The stored values obey

$$
u=R(a),\quad v=R(b),\quad D=N(u,v),\quad X=R(u/D),\quad Y=R(-v/D).
$$

The last two columns are the rounded diagonal $R(R(uX)-R(vY))$ and the
rounded determinant product $R(DN(X,Y))$. [drift_verify.py](drift_verify.py)
decodes each bit pattern as a rational. For a magnitude in $[2^e,2^{e+1})$
it uses integer quotient and remainder with spacing $2^{e-23}$ to check
rounding. Every intermediate in this grid is finite, normal and nonzero.

## Two witnesses

At $a=10^{-5}$ and $b=1$, the exact determinant is $1+10^{-10}$. The
stored $u=2748779/2^{38}$ satisfies $0<R(u^2)<2^{-24}$, below half the
upward spacing at one. Both $R(1+R(10^{-10}))$ and $D$ equal one.
The stored inverse has $X=u$ and $Y=-1$. Evaluating the stored matrices
exactly gives

$$
uX-vY=1+u^2,\qquad (u^2+v^2)(X^2+Y^2)=(1+u^2)^2>1.
$$

Both final binary32 checks return one (`0x3f800000`). The same rounding
that lost the small square masks the error in the inverse.

At $a=10^{-5}$ and $b=1/3$, the longitudinal square is again absorbed.
Both final checks return $1-2^{-24}$ (`0x3f7fffff`), one representable
step below one.

Across the grid, 72 determinants lose the longitudinal term, 18 rounded
diagonals differ from one and 73 rounded determinant products differ from
one. Exact evaluation of the stored matrix entries detects determinant
drift in all 84 rows.
