# Spectral gaps and the Dirac point at half filling

[The spectral verifier](dirac_verify.py) checks the isotropic nearest-neighbor
square lattice with hopping and spacing equal to one. It certifies 5,004 open
gaps and 87 closed middle gaps over the 269 reduced fluxes $0<p/q<1$ with
$q\le 29$. The Diophantine equation alone cannot decide whether a gap opens.
For the physical setting and the half-flux dispersion, see
[Iskin, Phys. Rev. A 97, 013618, Sec. II A](https://doi.org/10.1103/PhysRevA.97.013618).

## From a period of the lattice to a polynomial

Write $v_j=2\cos(k_y+2\pi pj/q)$. The Harper equation and Bloch condition are

$$
u_{j+1}=(E-v_j)u_j-u_{j-1},\qquad u_{j+q}=e^{iqk_x}u_j.
$$

Let $T_j$ have rows $(E-v_j,-1)$ and $(1,0)$ and set $M=T_{q-1}\cdots T_0$.
Since $\det M=1$, the Bloch condition requires $\operatorname{tr}M=2\cos(qk_x)$.
For $e^{iqk_x}\ne\pm1$ the two multipliers are distinct, so each Bloch
eigenspace has dimension one. The Bloch Hamiltonian is Hermitian and has
$q$ real simple eigenvalues. Thus the monic degree-$q$ polynomial
$\operatorname{tr}M-2\cos(qk_x)$ equals its characteristic polynomial.
Continuity extends the identity to both exceptional multipliers.

Shifting $k_y$ by $2\pi p/q$ cyclically permutes the transfer matrices.
The trace has Fourier degree at most $q$, so only modes $0,\pm q$ survive.
Taking the same exponential from each $-v_j$ gives coefficient
$(-1)^{q+p(q-1)}=-1$ for each extreme mode. Hence the characteristic
polynomial is

$$
P(E)-w,\qquad w=2\cos(qk_x)+2\cos(qk_y),\qquad -4\le w\le4.
$$

Every interior $w$ can be realized with $e^{iqk_x}\ne\pm1$ by taking both
cosines equal to $w/4$. Each ordered root is then simple and varies
monotonically, with derivative $1/P'(E)$. Two distinct branches cannot
cover the same energy in their interiors because $E$ determines $w$.
Thus bands can touch only at a multiple root of $P(E)-4$ or $P(E)+4$.

## Double zero for every even denominator in the table

Write $q=2m$ and $\epsilon=(-1)^m$. At $E=0$ and $k_y=\pi/2$,
[the verifier](dirac_verify.py) multiplies both columns of $M$ exactly.
For $z=e^{i\pi/q}$ the potential is $z^{m+2pj}+z^{-m-2pj}$. Reducing
powers by $z^q=-1$ gives $M=\epsilon I$ in $\mathbb Z[z]/(z^q+1)$,
so this also holds at the stated complex value of $z$.
Taking $e^{iqk_x}=\epsilon$ gives two independent Bloch solutions.
The recurrence has only two initial values, so Hermiticity gives
multiplicity exactly two and $P(0)=4\epsilon$.

Translation by $m$ sites reverses the sign of $v_j$ since $p$ is odd.
Multiplication by $(-1)^j$ reverses the hopping sign and preserves the
Bloch condition. Together they send $H$ to $-H$ at fixed momentum.
Consequently the double zero lies at the center and

$$
P(E)-4\epsilon=E^2\prod_{a=1}^{m-1}(E^2-\lambda_a^2),
$$

where $\lambda_a>0$ are the positive energies at the node. Both cosines
must equal $\epsilon$ there. This gives $q$ nodes per magnetic Brillouin
zone of size $(2\pi/q)\times 2\pi$. At displacement $\delta k$,

$$
w-4\epsilon=-\epsilon q^2|\delta k|^2+O(|\delta k|^4),\qquad
E_\pm=\pm\frac{q}{\prod_a\lambda_a}|\delta k|+O(|\delta k|^3).
$$

This proves linear splitting. At $p/q=1/2$ the full dispersion is
$E_\pm=\pm2\sqrt{\cos^2 k_x+\cos^2 k_y}$. The two arithmetic choices
$t=\pm m$ in [the center table](data/centers.jsonl) describe a boundary
ambiguity. There is no gapped half-filled projector with a Hall Chern
number. Only the combined central pair has a band label.

## Excluding other contacts

The coefficients of $P$ belong to $\mathbb Z[\zeta_q]$ with
$\zeta_q=e^{2\pi i/q}$. To prove squarefreeness it suffices to exhibit a
reduction where the resultant with the derivative is nonzero. The verifier
checks primality of $\ell=8\operatorname{lcm}(2,\ldots,29)+1=18632716502401$
by trial division. For each $q$ it checks that $31^{(\ell-1)/q}$ has order
exactly $q$ modulo $\ell$. This defines a reduction of $\zeta_q$ because
the image is a root of the $q$th cyclotomic polynomial.

At $k_y=0$ compute $P(E)=\operatorname{tr}M+2$ in this field. Multiplying
out the transfer recurrence gives the trace as the open-chain determinant
on sites $0,\ldots,q-1$ minus the one on sites $1,\ldots,q-2$. Each step
of the determinant recurrence multiplies by $E-v_j$ and subtracts the
determinant from two steps back. The empty determinant is one.

At the proven double zero the verifier removes exactly $E^2$ and checks
that the remaining constant is nonzero. It tests both resulting endpoint
polynomials by the Euclidean algorithm against their derivatives. All
gcds are units. Any further multiple root in characteristic zero would
force a zero resultant after reduction, contradicting these checks.
