# What survives a change of variables?

An incoming wave and its reflection acquire different factors under the Schwarzschild parity transformation. The transmitted wave acquires exactly the same factor as the incoming one. This determines the complex transmission amplitude and leaves a relative phase when the reflection is nonzero.

There is a small arithmetic surprise in the square-lattice Ising calculation. The dual of a continued-fraction convergent to $\sqrt2-1$ lies on the other side of the fixed point, on a Pell curve of **twice** the absolute norm. Yet at $1/2$ the distance to its dual $1/3$ is $1/6$. The factor of two belongs to the norm of the image. The distance is $1/[q(p+q)]$.

The same quadratic number occurs in the contact geometry of the CaB₆ boron net. What can one actually deduce for that graph? Counting the exits from a single octahedron gives rigorous **lower bounds** for independent bond and site percolation on the infinite net. A separate calibration calculation gives a family of different galaxy evolution exponents with exactly the same proxy.

| Calculation | Result | Scope |
|---|---|---|
| Regge–Wheeler to Zerilli | $R_+=(A+i\omega)R_-/(A-i\omega)$, $T_+=T_-$ | Incidence from infinity, real $\omega>0$, $A=\lambda(\lambda+1)/(3M)$ |
| Dual coupling | $M(p/q)=(q-p)/(q+p)$ | All convergents including $0/1$ |
| CaB₆ | $p_c^{\rm bond}>3473/10000$, $p_c^{\rm site}>4513/10000$ | Ideal bridged octahedra, a common occupation probability |
| Galaxy proxy | $m_i\mapsto m_i E_i^\delta$ absorbs $q\mapsto q+\delta$ | Free positive mass calibration per object |

[Derivations and limits](ANALYSIS.md) · [Further tests](FUTURE_BACK_UNLOCKS.md) · [Recorded output](CERT.json)

Run from this directory with a standard Python 3.11 or later installation.

```sh
python3 -I -B verify.py | cmp - CERT.json
python3 -I -O -B verify.py | cmp - CERT.json
python3 -I -B -W error verify.py | cmp - CERT.json
sha256sum -c SHA256SUMS
```

The 812 checks include polynomial identities, exact finite enumerations and controls. The operator domains, asymptotic argument and exploration proof are given in the analysis.

**Prior work.** The transformations are classical. See [Chandrasekhar (1975)](https://doi.org/10.1098/rspa.1975.0066), [Glampedakis, Johnson and Kennefick (2017)](https://doi.org/10.1103/PhysRevD.96.024036) and [Kramers and Wannier (1941)](https://doi.org/10.1103/PhysRev.60.252). N1 covers the local algebraic certificates and their controls. N0 applies to priority for the percolation bounds. No claim of first discovery is intended.
