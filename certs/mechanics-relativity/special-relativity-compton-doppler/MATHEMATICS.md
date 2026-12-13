# Derivations and domains

Use $c=1$, positive rest masses and positive photon energies. For four-vectors
$P=(E,\mathbf p)$ and $Q=(F,\mathbf q)$ write $P\cdot Q=EF-\mathbf p\cdot\mathbf q$.
A massive particle has $P^2=m^2$ and $E>0$. The boost identity holds even for
zero, past-directed and spacelike inputs. With units restored the invariant
is $E^2-c^2|\mathbf p|^2$, equal to $m^2c^4$ on the mass shell.

## Collinear boosts

Let $t=\tanh(\phi/2)$ be rational with $|t|<1$. Set

$$
g=1+t^2,\quad b=2t,\quad h=1-t^2,\quad
\beta=b/g,\quad \gamma=g/h,\quad \gamma\beta=b/h.
$$

The identity $g^2-b^2=h^2$ gives $\gamma^2-(\gamma\beta)^2=1$ and
$|\beta|<1$. A passive boost to a frame moving along $+x$ sends
$(E,p_x)$ to $((gE-bp_x)/h,(gp_x-bE)/h)$ and fixes $p_y,p_z$.
This is the [usual Lorentz transformation](https://pdg.lbl.gov/2024/download/db2024.pdf#page=268).
Define $D=(1+t)/(1-t)=\gamma(1+\beta)>0$. The same transformation sends
$E-p_x$ to $D(E-p_x)$ and $E+p_x$ to $(E+p_x)/D$. Multiplication
proves $P'^2=P^2$ for every input.

For any two speeds $a,c_1$ strictly between $-1$ and $1$, $1+ac_1>0$.
With $v=(a+c_1)/(1+ac_1)$,

$$
1-v^2=\frac{(1-a^2)(1-c_1^2)}{(1+ac_1)^2}>0,\qquad
\frac{1+v}{1-v}=\frac{1+a}{1-a}\frac{1+c_1}{1-c_1}.
$$

The second equality certifies $D(v)=D(a)D(c_1)$ by positivity because
$D(a)^2=(1+a)/(1-a)$. Even $a=1/2$ gives $D(a)^2=3$, so the squared
identity extends the check to speeds with irrational $D$.
For generators $t,r$ the composite generator is $(t+r)/(1+tr)$,
also in $(-1,1)$ by the first identity. Substitution gives the product of
the boost matrices and the unsquared product of their rational factors.
Since $D=\exp(\phi)$, this proves rapidity addition without numerical
logarithms, trigonometric functions or square roots.

## Photon directions

Write $x=\cos\theta$, $y=\sin\theta$. The rational chart
$((1-u^2)/(1+u^2),2u/(1+u^2))$ covers the rational unit circle except
$(-1,0)$, which the tables include explicitly. Boost the null vector
$\omega(1,x,y,0)$ and divide by its transformed energy. The resulting
[frequency and direction transformation](https://farside.ph.utexas.edu/teaching/355/Surveyhtml/node152.html) is

$$
f=\frac{\nu'}{\nu}=\gamma(1-\beta x)>0,\qquad
X=\frac{x-\beta}{1-\beta x},\qquad Y=\frac{y}{f}.
$$

Nullness gives $X^2+Y^2=1$. The azimuth about the boost axis is unchanged,
so the solid-angle ratio is $J=dX/dx=(1-\beta^2)/(1-\beta x)^2=1/f^2$.
For $\beta>0$, $X-x=-\beta(1-x^2)/(1-\beta x)$ is negative off the axis.
Directions of propagation move toward $-x$, and apparent source directions
move toward $+x$. The angular element shrinks wherever $f>1$.
At $X=0$ we have $x=\beta$ and $f=1/\gamma$, strictly less than one
for a nonzero boost. At $x=0$ the ratio is instead $\gamma$.

## Compton scattering

Let $p=(m,0,0,0)$, $k=\omega(1,1,0,0)$, $k'=q(1,x,y,0)$ and
$p'=p+k-k'$. Since both photons are null, the electron shell gives

$$
0=p'^2-m^2=2[m\omega-q(m+\omega(1-x))].
$$

The coefficient $d=m+\omega(1-x)$ is positive for every $-1\le x\le1$.
The unique solution and the equivalent reciprocal shift are

$$
q=\frac{m\omega}{d},\qquad \frac1q-\frac1\omega=\frac{1-x}{m}.
$$

Here $\omega$ denotes photon energy. Restoring units gives the
[ordinary wavelength shift](https://farside.ph.utexas.edu/teaching/355/Surveyhtml/node153.html)
$\Delta\lambda=(h_{\rm P}/mc)(1-x)$ with Planck constant $h_{\rm P}$.
The table stores the reciprocal energy difference. The solution for $q$
needs only $x$. The vector records use directions with rational $y$ as well.

Energy conservation gives $T=p'^0-m=\omega-q=\omega^2(1-x)/d$.
Forward scattering alone has $T=0$. With $T_{\max}=2\omega^2/(m+2\omega)$,

$$
T_{\max}-T=\frac{m\omega^2(1+x)}{(m+2\omega)d}\ge0,\qquad
\omega-T_{\max}=\frac{m\omega}{m+2\omega}>0.
$$

Only backscattering reaches the edge. A free electron cannot take the
entire photon energy. Finally $s=(p+k)^2=m^2+2m\omega$,
$t=(k-k')^2=-2\omega q(1-x)$ and $u=(p-k')^2=m^2-2mq$ sum to $2m^2$
by the same shell equation. These $t,u$ are Mandelstam invariants.

## Invariant mass and forbidden channels

For future particles of masses $m,n$ append the masses to the spatial
vectors to form Euclidean vectors $A=(\mathbf p,m)$ and $B=(\mathbf q,n)$.
On shell $|A|^2=E^2$ and $|B|^2=F^2$. Expansion gives

$$
E^2F^2-(A\cdot B)^2=\sum_{i<j}(A_i B_j-A_j B_i)^2\ge0.
$$

Thus $EF\ge A\cdot B$, or $P\cdot Q\ge mn$. In particular,
$(P+Q)^2\ge(m+n)^2$. A single real photon has invariant mass zero
and cannot decay into a pair with invariant square at least $4m_e^2$.
Another participant must exchange four-momentum.

For $m>0$ and a real photon $Q=k$ with $n=0$, the mass terms in the sum
alone give $m^2|\mathbf k|^2>0$. Thus $(P\pm k)^2-m^2=\pm2P\cdot k$
is strictly positive for absorption and strictly negative for emission.
In the electron rest frame these discrepancies are $\pm2m\omega$.
Neither process ends with one free on-shell electron.

## Creation thresholds

Summing the pair bounds gives $s\ge(\sum_i m_i)^2$ for any set of future
massive products. Equality is attainable by assigning each product the
fraction $m_i/\sum_j m_j$ of the total four-momentum at threshold.
They are then at rest relative to one another. This argument establishes
kinematic accessibility, without a claim about reaction rates.

* For a photon on a stationary target of mass $M$ which survives intact,
  $s=M^2+2M\omega$. Requiring $s=(M+2m_e)^2$ gives
  $\omega_{\rm th}=2m_e+2m_e^2/M$. The electron target costs $4m_e$.
  The excess is strictly positive at finite $M$ and vanishes as $M$ grows.
* For $pp\to ppp\bar p$, put $m=m_p$. The
  [fixed-target invariant](https://www2.oberlin.edu/physics/dstyer/Modern/RelativisticDynamics.pdf#page=49)
  is $s=2m^2+2mE$. Equating it to $16m^2$ gives incident total energy
  $7m$ and kinetic energy $6m$. Opposed equal beams have $s=4E^2$.
  Each beam needs total energy $2m$ and kinetic energy $m$. The two
  kinetic energies sum to $2m$.

All three initial invariants grow strictly with the positive incident energy.
Less energy cannot produce the specified final state.

## Counterexamples

**Speed addition.** Two speeds of $3/4$ give the Galilean result $3/2$,
outside the relativistic light cone. The Lorentz result is $24/25$ with
gap $(7/25)^2$.

**Hypothetical superluminal signals.** Observers A and B meet at the origin.
B moves at $4/5$ with $\gamma=5/3$. Suppose each can send signals at speed
three in their own rest frame. In A's $(t,x)$ coordinates A sends at
$(1,0)$ and B immediately relays at $(15/11,12/11)$. In B's coordinates
the relay is $(9/11,0)$. The return ray of velocity $-3$ meets A at
$(135/121,-108/121)$ in B's coordinates, hence $(81/121,0)$ in A's.
Both legs are spacelike and advance in the respective sender's time.
A receives the reply before sending. This is a conditional causality
obstruction, with no assumption that such signals exist.

**Binary32 cancellation.** At $m=1$ and $\gamma=10^4$ the exact momentum
has $p^2=99\,999\,999$. It is irrational. Put $L=1/20000$ and
$H=L(1+3/10^9)$. Squaring the positive endpoints gives
$(E-H)^2<p^2<(E-L)^2$, so $0<L<E-p<H$. Both $p$ and the energy
recomputed from the rounded dispersion relation round to $10000$.
The naive difference is zero with relative error one.

The rationalized binary32 result $1/(E+p)$ rounds to
$13743895/274877906944$. The entire interval $[L,H]$ lies inside its
rounding cell of half-width $2^{-39}$. The relative error is below
$3/10^8$. The separate rational control $E=10000+L/2$, $p=10000-L/2$
has $E^2-p^2=1$ and $E-p=L$ exactly.
