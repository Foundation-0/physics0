# The Laplace–Runge–Lenz vector and the hydrogen spectrum

This repository checks the Kepler identities, the bound-state $\mathfrak{so}(4)$
algebra and the hydrogen spectrum with integer and rational arithmetic. It
also checks how an inverse-square term lifts the orbital degeneracy. The
classical Poisson identities and quantum differential identities are formal
calculations for $\rho>0$. The tables give the finite test domains.

## Reproduce

Run on Linux with Python 3.10 or newer, Make, `sha256sum` and a C11 compiler
supporting the flags in [Makefile](Makefile), ASan and UBSan. The Python code
uses only the standard library. All checks run offline.

```sh
make check
make bench
make clean
```

`make check` sets `OMP_NUM_THREADS=1`, regenerates the data in a temporary
directory, checks every SHA-256 digest and compares the output of
`python3 -I -B`, `python3 -I -O -B` and `python3 -I -B -W error` byte for byte.
It runs the native suite twice, optimized and sanitized. A failed proof,
surviving mutation or mismatched bit exits with a nonzero status.

[generate.py](generate.py) writes canonical JSONL with reduced rational
strings. [verify.py](verify.py) checks the [manifest](data/SHA256SUMS), record
order, coverage and values without importing the producer. The native
program enumerates its own inputs and uses a separate reference calculation.

| Check | Domain | Result |
|---|---|---|
| Kepler | 108 signed quadruples, 125 momenta each | 13,500 states and 52 formal zeros |
| Quantum operators | Differential operators with symbolic coupling | 27 identities and 3 broken components |
| Pauli matrices | All 36 ordered pairs of dimensions 1 through 6 | 1,080 commutators, 21 orbital multiplets |
| Rydberg–Ritz | $1\le a<b<c\le64$ and every pair | 2,016 lines and 41,664 sums |
| Electric dipole | $\ell,\ell'=0,\ldots,5$, all magnetic numbers, three polarizations | 150 nonzero and 3,738 zero angular factors |
| Native LRL | 2,712 quadruples, 729 momenta, two parameter pairs | 3,954,096 states |
| Native Ritz | All triples through 192 plus 808 consecutive triples | 1,162,088 sums |

## Classical dynamics

For $\rho=\lVert r\rVert$, $m,k>0$, let $L=r\times p$,
$H=p^2/(2m)-k/\rho$ and $A=p\times L-mkr/\rho$.
[classical.py](classical.py) differentiates with
$D_i=\partial_{r_i}+(r_i/\rho)\partial_\rho$ and reduces the resulting
Laurent polynomials by $z^2=\rho^2-x^2-y^2$. With $\{r_i,p_j\}=\delta_{ij}$,
both $\{H,L_i\}$ and $\{H,A_i\}$ vanish. The three generator brackets
give $\epsilon_{ijk}$ times $L_k$, $A_k$ and $-2mH L_k$ for the ordered
pairs $(L,L),(L,A),(A,A)$.

$$
A\cdot L=0,\qquad A^2=m^2k^2+2mHL^2,\qquad r\cdot A=L^2-mk\rho .
$$

The last equality gives $\rho(1+e\cos\phi)=L^2/(mk)$ with
$e^2=A^2/(mk)^2$. The dot product avoids square roots and an undefined
periapsis angle for circles. For $L\ne0$, the sign of $H$ is the sign of
$e^2-1$. The grid contains 6,543 noncircular ellipses, 42 circles with
$2mHL^2=-m^2k^2$, 191 parabolas and 6,376 hyperbolas. The 348 radial
states have $e^2=1$ independently of energy.

The two Kepler files exhaust $x^2+y^2+z^2=d^2$ for integers $1\le d\le6$
and $u,v,w\in[-2,2]\cap\mathbb Z$. Write $s=1+((x+2y+3z)\bmod3)$.
Each row uses $r=(x,y,z)/s$, $p=(u,v,w)/2$, $m=(3+u)/2$ and $k=(4+w)/3$.
The producer contracts a triple product. The verifier takes two cross products.

## Pauli’s bound-state algebra

[operators.py](operators.py) puts every derivative to the right by the
product rule and expands even radial powers after clearing denominators.
For $p=-i\hbar\nabla$ it uses the [symmetrized vector](https://arxiv.org/pdf/1805.01610#page=2)
$A=(p\times L-L\times p)/2-mkr/\rho$. It verifies conservation,
orthogonality in both orders and the operator correction

$$
A^2=m^2k^2+2mH(L^2+\hbar^2).
$$

On a negative energy eigenspace set $\mathcal L=L/\hbar$,
$K=A/(\hbar\sqrt{-2mE})$ and $J_\pm=(\mathcal L\pm K)/2$.
[pauli.py](pauli.py) realizes each spin $j$ on homogeneous polynomials of
degree $2j$. The monomial $x^s y^t$ has squared norm $s!t!$. This keeps
entries in $\mathbb Q(i)$ and gives an explicit metric for adjoint checks.
The matrices realize
$\mathfrak{so}(4)\cong\mathfrak{su}(2)_+\oplus\mathfrak{su}(2)_-$.
Each copy satisfies $[J_a,J_b]=i\epsilon_{abc}J_c$ and the copies commute.
The identity $\mathcal L\cdot K=J_+^2-J_-^2$ selects equal spins, with
30 unequal-spin controls.

$$
C_1=\mathcal L^2+K^2=4j(j+1)=n^2-1,\qquad
E_n=-\frac{mk^2}{2\hbar^2(C_1+1)}=-\frac{R_E}{n^2}.
$$

Here $R_E=mk^2/(2\hbar^2)$ is an energy. The corresponding wavenumber
scale is $R_E/(hc)$, equal to $R_\infty$ for hydrogen with infinite nuclear
mass. The calculation omits spin interactions, recoil and radiative shifts.

For each $\ell=0,\ldots,n-1$ the code lowers the highest vector
$(x_1y_2-y_1x_2)^{n-1-\ell}(x_1x_2)^\ell$. It checks the Gram matrix,
both ladders, $\mathcal L_z$ and $\mathcal L^2$ on all 91 columns across
the six shells. Thus $j\otimes j=\bigoplus_{\ell=0}^{2j}\ell$ with one
copy of each multiplet and $\sum_\ell(2\ell+1)=n^2$.

| $n=2j+1$ | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| Coulomb orbitals | 1 | 4 | 9 | 16 | 25 | 36 |
| Including electron spin | 2 | 8 | 18 | 32 | 50 | 72 |
| Oscillator orbitals at $N=n-1$ | 1 | 3 | 6 | 10 | 15 | 21 |

[shells.py](shells.py) enumerates oscillator occupations
$n_x+n_y+n_z=N$, giving $\binom{N+2}{2}$. On this space it checks
$E_{ij}=x_i\partial_j$ and the traceless generators
$E_{ij}-\delta_{ij}N I/3$, including adjoints and 9,072 bracket actions.
The traceless combinations realize the complexified $\mathfrak{su}(3)$
algebra. The occupation count and the algebra supply separate checks.

## Breaking the hidden symmetry

For $H_\alpha=H-\alpha/\rho^2$ the exact classical brackets are

$$
\{H_\alpha,L\}=0,\qquad
\{H_\alpha,A\}=2\alpha(r\times L)/\rho^4,\qquad
\lVert\{H_\alpha,A\}\rVert^2=4\alpha^2 L^2/\rho^6 .
$$

With this bracket order the time derivative has the opposite sign.
The drift is nonzero for $\alpha\ne0$ and $L\ne0$. The quantum operator
check also gives three nonzero commutators with $A$ and zero with $L$.
To test the spectrum separately, the radial calculation uses atomic units
$m=k=\hbar=1$. Exact Laguerre integrals give the [first-order slopes](https://www.damtp.cam.ac.uk/user/tong/aqm/aqmseven.pdf#page=7)
$-\langle\rho^{-2}\rangle=-2/[n^3(2\ell+1)]$ for all 21 subshells.
They distinguish $\ell$ and preserve magnetic degeneracy.

For a finite example take $\alpha=35/288<1/8$. The reduced radial function
uses the larger exponent $t$ solving $t(t-1)=\ell(\ell+1)-2\alpha$ at the
origin. With $\nu=n_r+t$, $x=2\rho/\nu$, the code differentiates
$u=x^t e^{-x/2}L_{n_r}^{2t-1}(x)$ twice and checks every coefficient
of the radial equation. The levels continuing from $2s$ and $2p$ have
$t=7/12,23/12$ and $E=-72/361,-72/529$ respectively. The example
is a central perturbation. It omits other relativistic corrections.

## Spectral lines and binary32

[spectra.py](spectra.py) checks positive normalized wavenumbers
$f(a,b)=a^{-2}-b^{-2}$ and $f(a,b)+f(b,c)=f(a,c)$. The 305 lines with
$a=1,\ldots,5$ carry the Lyman, Balmer, Paschen, Brackett and Pfund labels.
The [electric dipole rules](https://www.nist.gov/pml/atomic-spectroscopy-compendium-basic-ideas-notation-data-and-formulas/atomic-spectroscopy)
are checked by integrating spherical harmonics via Rodrigues' formula.
The squared angular factor for $C^1_q$ is nonzero exactly when
$\Delta\ell=\pm1$ and $\Delta m=q\in\{-1,0,1\}$ on the grid.
All 858 same-$\ell$ entries vanish. These are angular tests only.
Radial transition strengths are outside their scope.

For adjacent levels the exact gap is $(2n+1)/(n^2(n+1)^2)$.
The [binary32 witnesses](data/binary32.jsonl) use 64-bit integer squares, followed
by nearest-even conversion, reciprocal and subtraction. The verifier rounds
with integer division. C checks the actual binary32 encodings independently.

| Lower $n$ | Relative error of the naive difference |
|---:|---:|
| 200 | $6.91\times10^{-8}$ |
| 500 | $2.84\times10^{-6}$ |
| 1,000,000 | 3.00% |
| 10,000,000 | 15.30% |
| 22,500,000 | 100% |

At the last level the rounded denominators differ but both reciprocals
have bits `270e5603`. Their difference is exactly zero. Rounding the exact
positive gap once gives `1b54444d`. The lost information precedes subtraction.

## Native bounds and timings

The [native engine](native/) uses signed 64-bit lanes, per-function AVX2 and
AVX-512F targets and runtime CPU feature checks. It runs every supported path and retains
a scalar fallback. The two SIMD paths use signed 32-by-32 widening multiplies.
Every multiply input fits 32 bits. Products and sums fit 64 bits.

* For integer $1\le d=\rho\le32$, $|p_i|\le4$ and $(m,k)=(1,1),(2,3)$,
  set $B=dA$ and $Q=2mdH=dp^2-2mk$. Check $B\cdot L=0$ and
  $B^2=(mkd)^2+dQL^2$. Bounds are $|L_i|\le256$, $|B_i|\le65728$,
  $L^2\le196608$ and $|dQ|\le49152$. The reference uses a Gram determinant.
* For each $a<b<c$, the kernel returns three unreduced fractions and
  both sides of $(b^2-a^2)c^2+(c^2-b^2)a^2=(c^2-a^2)b^2$.
  The extra triples are $(a,a+1,a+2)$ for $191\le a\le998$.
  Squares are at most $10^6$, pair denominators at most $10^{12}$ and
  the reference common denominator $(abc)^2$ at most $10^{18}$.

The verifier compares all output bits, including unused lanes. Tests inject
168 Python faults and $410+578s$ native faults for $s$ available paths.
These include damaged certificates, wrong signs and orderings, broken
ladder columns, invalid bounds, and low and high bit flips across SIMD
lanes and scalar tails.

`make bench` reports median time per row and speedup over a scalar build
with automatic vectorization disabled. Seven samples rotate execution order.
Each sample repeats a warm 256-row batch 32,768 times. Input generation
and verification are outside the timed interval. Results depend on the host.

[Apache-2.0 license](LICENSE)
