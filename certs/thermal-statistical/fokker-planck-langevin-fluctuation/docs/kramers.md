# Why eliminating velocity changes the process

Let $m,k,\gamma,\theta=k_B T$ be positive, with mass $m$, spring constant $k$
and drag $\gamma$. For $z=(x,v)^T$, write $dz=Fz\,dt+\sqrt{2D}\,dW$ with
standard Brownian motion. The harmonic Kramers process has

$$
F=\begin{pmatrix}0 & 1 \\ -k/m & -\gamma/m\end{pmatrix},
\qquad D=\operatorname{diag}(0,\gamma\theta/m^2),
\qquad S=\operatorname{diag}(\theta/k,\theta/m).
$$

Only velocity receives noise, so $D$ has rank one. The drift has negative
trace and positive determinant. The identity $FS+SF^T=-2D$ gives a stationary
Gaussian with covariance $S$. Both mean kinetic and potential energies equal
$\theta/2$. The velocity variance is $\theta/m$, which becomes $\theta/\gamma$
if mass and drag have equal numerical values in the chosen units.

The stationary current divided by the density is
$(F+DS^{-1})z=(v,-kx/m)^T$. This Hamiltonian flow conserves energy.
Physical time reversal flips velocity via $E=\operatorname{diag}(1,-1)$.
Since $ESE=S$ and $E(FS)E=SF^T$, exponentiation gives
$E e^{Ft} S E=S e^{F^Tt}$. This relates the forward and reversed two-time
covariances. The Gaussian process therefore obeys detailed balance under
velocity reversal. Treating both coordinates as even would require $FS=SF^T$,
which fails.

## Position alone fails a Gaussian Markov identity

For $t\ge0$, the stationary position covariance
$C(t)=(e^{Ft}S)_{11}$ has $C(0)=\theta/k$, $C'(0^+)=0$ and
$C''(0^+)=-\theta/m$. The overdamped equation with drift $-kx/\gamma$ and
diffusion $\theta/\gamma$ has the same position variance and right slope
$-\theta/\gamma$.

For a stationary Gaussian Markov process, the past and future are independent
conditional on the present. Their conditional covariance must vanish, giving
$C(t+s)C(0)=C(t)C(s)$ for $s,t>0$. The mixed right derivative of the
difference at the origin must vanish as well. For Kramers dynamics it is

$$
C''(0^+)C(0)-C'(0^+)^2=-\frac{\theta^2}{mk}<0.
$$

The obstruction holds at every finite positive mass, including critical
damping. It leaves open the accuracy of an overdamped approximation on long
time scales. [The exact checker](../scripts/kramers.py) tests 81 parameter
tuples and seven corruptions per tuple, including reversal without a velocity
flip and substitution of the overdamped slope.
