# Projection, pressure modes and minimum dissipation

## Spaces and boundary conditions

On an $n_x\times n_y$ rectangular grid let $n=n_xn_y$ and
$A=h_xh_y$ with positive rational spacings. Order cells by increasing
$y$, then increasing $x$ within each row. Each cell owns the horizontal
velocity on its east face and the vertical velocity on its north face.
Store all horizontal components followed by all vertical components, in
cell order. Periodic faces wrap. At solid walls omit the boundary normal
velocities, fixed at zero. Tangential values are prescribed at the walls
half a step beyond the adjacent samples. The pressure projection acts on
free face velocities. Its output has the same fixed normal boundary flux.

For a cell $c$ with face velocities $u_E,u_W,v_N,v_S$ and a face $f$
oriented from cell $a$ to cell $b$ in direction $d$, use

$$
(Du)_c=(u_E-u_W)/h_x+(v_N-v_S)/h_y,\qquad
(Gp)_f=(p_b-p_a)/h_d.
$$

In $p^TDu$, each face contributes $(p_a-p_b)u_f/h_d$. Thus
$D=-G^T$ on both grids. Multiplication of both inner products by $A$
preserves the adjoint relation. A field with $Gp=0$ agrees across every
interior link. The cell graph is connected, so $DG=-G^TG$ has only
constant pressure in its kernel and rank $n-1$.

## Exact projection

The right hand side $Dw$ sums to zero. Therefore $DGp=Dw$ has a unique
solution with $p_0=0$. With $u=w-Gp$ one obtains

$$
Du=0,\qquad u^TGp=-(Du)^Tp=0,\qquad A w^Tw=A u^Tu+A (Gp)^T(Gp).
$$

The generator assembles the pressure normal equations one face at a time.
The verifier independently builds the cell flux and face jump matrices,
checks the adjoint relation entry by entry and reduces their product over
the rationals. It checks the gauge, sum, divergence, adjoint pairing with
$w$, orthogonality and all three squared norms in the order $w,u,Gp$.
The prescribed input on face $k$ is
$(((7k^2+11k+2)\bmod 29)-14)/(1+(k\bmod 5))$, starting at $k=0$.

## Periodic collocated obstruction

For collocated pressures the horizontal derivative is
$(p_{i+1,j}-p_{i-1,j})/(2h_x)$, with the corresponding vertical formula.
These periodic differences are skew-adjoint by shifting the sums. Thus
$D_cG_c=-G_c^TG_c$ and its kernel consists precisely of pressures with
both derivatives zero. Such pressures are invariant under shifts of two
cells in each coordinate. For even $n_x,n_y$ there are four parity
classes. The mutually orthogonal modes

$$
1,\quad (-1)^i,\quad (-1)^j,\quad (-1)^{i+j}
$$

span this space. The composition has rank $n-4$. This result concerns
the composed central differences. A direct nearest-neighbor Laplacian has
a different kernel. The verifier tests the four fields and reduces the
composed matrix independently. Even when a dimension equals two, equal
neighbors cancel. On the MAC grid every face detects the checkerboard,
with total squared gradient norm $4nA(h_x^{-2}+h_y^{-2})$.

| Periodic cells | Spacings | Rank of $D_cG_c$ | Rank of $DG$ |
| --- | --- | ---: | ---: |
| 2 × 2 | 1, 1 | 0 | 3 |
| 4 × 2 | 1/7, 2/3 | 4 | 7 |
| 4 × 4 | 2/3, 2/3 | 12 | 15 |
| 6 × 4 | 5/3, 1/11 | 20 | 23 |
| 8 × 6 | 1/64, 9/2 | 44 | 47 |

## Moving-lid Stokes minimum

The wall cases prescribe tangential velocity $U$ on the top wall and
zero elsewhere. The fluid has no body force. Write $Bz$ for the vector
of differences of neighboring samples of the same velocity component,
including one row per wall contact. Each wall row selects the adjacent
sample. The corresponding entry of $t$ is the prescribed component at
the wall. Interior entries of $t$ are zero. Use diagonal weights $W$ of
$1/h_d^2$ for full steps in direction $d$ and $2/h_d^2$ for tangential
wall contacts. In a half cell the squared slope is multiplied by four and
the integration volume is halved. Define

$$
L=A B^T W B,\qquad \Phi(z)=\mu A (Bz-t)^T W (Bz-t).
$$

The generator solves a pressure-constrained linear system using a
four-neighbor velocity stencil. The verifier enumerates differences and
wall contacts, then checks each equation

$$
Du^*=0,\qquad \mu B^T W(Bu^*-t)+Gp=0.
$$

Pairing with $u^*$ gives the independent wall work identity
$\Phi(u^*)=-\mu A\,t^T W(Bu^*-t)$. Pairing with **any** perturbation
$q$ satisfying $Dq=0$ and homogeneous wall values makes the linear
cross-term vanish. Expansion gives

$$
\Phi(u^*+q)-\Phi(u^*)=\mu q^T L q=\mu\|L^{1/2}q\|^2 .
$$

If $Bq=0$, each velocity component is constant on its connected sample
grid, and its wall rows force that constant to vanish. Thus the surplus
is strictly positive for every nonzero admissible $q$. Fixed wall data
are essential here. On a fully periodic grid uniform translations have
zero dissipation.

For a second, finite-dimensional certificate, the free face count is
$m=2n-n_x-n_y$. Hence $\dim\ker D=m-n+1=(n_x-1)(n_y-1)$. At each
interior vertex form a loop around the four incident cells with signed
velocities $+h_x,+h_y,-h_x,-h_y$ on the bottom, right, top and left
links. With these columns in $C$, the verifier checks $DC=0$ and
$(BC)^TW(Bu^*-t)=0$, then proves every pivot in an exact $LDL^T$
factorization of $\mu C^T L C$ positive. This proves that the columns
are independent, span the entire kernel and yield strict positivity on
it. There are 1, 3, 9, 15 and 8 pivots for the 2 × 2, 4 × 2, 4 × 4,
6 × 4 and 3 × 5 wall grids, respectively.

Each record also evaluates a concrete perturbation using the projected
velocity as $q$. For the 2 × 2 wall case, $\mu=2/3$, $U=3/4$,
$u^*=(-1,1,1,-1)/16$ and $p=(0,1/4,-1/4,1/2)$. The dissipation is
$11/16$ and the surplus for $q=75u^*$ is $5625/16$.
