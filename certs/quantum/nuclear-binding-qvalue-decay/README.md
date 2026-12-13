# Nuclear binding, reaction thresholds and decay chains

This repository verifies exact identities for two rational parameter sets, synthetic reaction networks and linear decay chains. The numbers define test cases. They carry no experimental precision or prediction of a decay rate.

## Reproduce the checks

Run **`make check`** on Linux with Python 3.9+, GNU Make, `sha256sum`, `cmp` and a C11 compiler with target attributes and the address and undefined-behavior sanitizers. Python uses only the standard library.

The build sets `OMP_NUM_THREADS=1`, checks the complete `SHA256SUMS` manifest, regenerates each dataset in memory, runs the independent checkers, times the native kernels and repeats native verification under both sanitizers. The Python passes use `-I -B`, `-I -O -B` and `-I -B -W error`. No network access is needed.

| File in `data/` | Rows | Coverage |
| --- | ---: | --- |
| `semf.jsonl` | 14 | 182 term decompositions, 13,444 integer charges, 7 even-even pairs |
| `reactions.jsonl` | 50 | α, β⁻, β⁺, electron capture, neutron capture, fusion and fission |
| `threshold.jsonl` | 585 | 405 scattering cases and 90 decays of each arity |
| `decay.jsonl` | 72 | 60 distinct-rate cases, 6 pole collisions, 6 binary32 witnesses |

Each `generate_*.py` writes canonical JSON Lines or checks byte equality with `--check`. The corresponding `verify_*.py` reads the data directly. Producers and checkers share no project code. Rationals are reduced strings such as `"-7/5"` or `"3"`. The checkers reject 14,130 mutations per pass by testing the records independently of their hashes.

Use `make regenerate` to rewrite data and hashes, `make bench` to repeat native verification and timing, `make sanitize` to run the instrumented build and `make clean` to remove executables.

## Binding and the isobar minimum

Masses in this section are rest energies in MeV, with $c=1$. The exact inputs are $n=939.565$, $p=938.272$, $e=0.511$, $H=p+e$ and $u=931.494$. Atomic electron binding and neutrino masses are set to zero. The atomic mass is $M=ZH+(A-Z)n-B$, the nuclear mass is $M-Ze$ and the atomic mass excess is $M-Au$.

The five signed binding terms use the $Z^2$ Coulomb convention. With $A=k^3$,

$$
B=a_V A-a_S k^2-a_C Z^2/k-a_A(A-2Z)^2/A+\delta.
$$

| Profile | $a_V$ | $a_S$ | $a_C$ | $a_A$ | $a_P$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| I | 15.7 | 17.8 | 0.71 | 23.7 | 12 |
| II | 15.6 | 18.1 | 0.64 | 24 | 12.5 |

For odd $A$, $\delta=0$. Even cubes require a square for rational square-root pairing. We use $A=m^6$, where $\delta=(-1)^Z a_P/m^3$. At the same continuous $Z$ the odd-odd mass branch lies $2a_P/m^3$ above the even-even branch.

Let $D=n-H$ for atoms or $D=n-p$ for nuclei. Write $h=a_C/k+4a_A/A>0$ and $C=A(n-a_V+a_A)+a_S k^2$. Completing the square gives

$$
Z^*=\frac{4a_A+D}{2h},\qquad M+\delta=C-h(Z^*)^2+h(Z-Z^*)^2.
$$

The last term vanishes only at $Z^*$. The checker recovers the unpaired quadratic by finite differences at 0, 1 and 2, checks both vertex expansions coefficient by coefficient and scans all integer charges from 0 to $A$ for atomic minima.

For profile II at $A=64$, the gap is $25/8$ MeV. At $Z=28$ and $30$, each of β⁻, β⁺ and electron capture has negative $Q$. Yet the net double β⁻ energy from 28 to 30 is $251/250$ MeV. Single-step stability permits a lower isobar two charges away.

## Reaction bookkeeping

The network uses bare nuclei, explicit leptons and photons. For non-cube fragments the input is a rational binding energy. Each reaction conserves baryon number, signed electric charge and electron lepton number. A channel with negative $Q$ can still conserve all three. Closed fission, capture and fusion paths have zero net $Q$.

Define the reference defect of **each** particle by $\widetilde B=An+Z(p-n)-m$, with signed charge $Z$. Summing cancels the conserved terms, so

$$
Q=\sum_{\rm in}m-\sum_{\rm out}m
=\sum_{\rm out}\widetilde B-\sum_{\rm in}\widetilde B.
$$

For nuclei $\widetilde B=B$. If neutron and proton counts are separately conserved and only photons accompany the nuclei, the change in ordinary nuclear binding equals $Q$. Weak channels require the following [rest-mass corrections](https://public.websites.umich.edu/~ners311/CourseLibrary/bookchapter15.pdf#page=5). Here $G=B_{\rm out}-B_{\rm in}$ sums nuclear binding only, and $X$ is incoming minus outgoing atomic mass excess.

| Channel | $Q-G$ | $Q$ from atomic masses |
| --- | ---: | ---: |
| β⁻ | $n-p-e$ | $X$ |
| β⁺ | $p-n-e$ | $X-2e$ |
| Electron capture | $p+e-n$ | $X$ |

## Energy thresholds and obstructions

For a stationary target, set $I=m_a+m_X$, $F=m_b+m_Y$, $Q=(I-F)c^2$. For $Q<0$ put $L=-Q$. The nonrelativistic relative kinetic energy is $T m_X/I$. At $T=L$ the shortfall is $L m_a/I>0$. Setting the relative energy equal to $L$ gives $T_{\rm NR}=LI/m_X>L$.

The lab invariant $s(T)=I^2c^4+2m_Xc^2T$ reaches its minimum final value $F^2c^4$ at

$$
T_{\rm rel}=\frac{L(I+F)}{2m_X}
=T_{\rm NR}+\frac{Q^2}{2m_Xc^2}>T_{\rm NR}.
$$

The invariant is short by exactly $Q^2$ at $T_{\rm NR}$. These are algebraic checks of the NR approximation and the relativistic equation separately. All 243 endothermic cases verify the strict ordering. Other cases have zero minimum lab kinetic energy.

In a parent rest frame, $\sum E_j\geq\sum m_jc^2$. For 108 two- or three-product decays the parent lies below that bound. The 72 boundary and open controls supply an exact squared momentum and check both mass shells with any third product at rest.

## Bateman certificates

One parent population $N_0>0$ feeds an unbranched chain with stable terminal $\lambda_m=0$. With distinct rates, the transform of state $k$ satisfies

$$
\sum_{i=1}^{k}\frac{C_{k,i}}{s+\lambda_i}
=\frac{N_0\prod_{j<k}\lambda_j}{\prod_{j\le k}(s+\lambda_j)}.
$$

The generator takes residues at $-\lambda_i$. The checker clears denominators and evaluates at $k$ positive integers. A difference polynomial of degree at most $k-1$ with those roots vanishes identically. Row sums are $N_0\delta_{k1}$, or $\delta_{k1}$ after normalization by $N_0$. Each decaying column sums to zero and the stable column sums to $N_0$, proving conservation for all times.

With $\lambda_i=c_i\lambda_0$ and $r=\exp(-\lambda_0 t)$, each exponential is $r^{c_i}$. The checker evaluates chains of length 2 through 9 at $r=1,2/3,1/2,1/4,1/8$ and checks every population, activity and total.

For two unstable states write $a=c_1$, $b=c_2$. The daughter-to-parent activity ratio is

$$
R=\frac{b}{b-a}(1-r^{b-a}).
$$

If $b>a$, halving $r$ contracts the error from $b/(b-a)$ by $2^{-(b-a)}$. For the [secular regime](https://courses.ecampus.oregonstate.edu/ne581/four/decay_chains.htm) the corpus uses an explicit tolerance of $1/1000$ on the limiting excess above one. If $a>b$, then at $r=2^{-j}$ the ratio is $b(2^{j(a-b)}-1)/(a-b)\ge jb$, excluding a finite equilibrium.

Equal rates give a zero residue denominator. A pole of multiplicity $d$ requires a degree $d-1$ polynomial multiplying the exponential. In particular $N_0\lambda/(s+\lambda)^2$ inverts to $N_0\lambda t\exp(-\lambda t)$. The checker proves nonzero leading coefficients, verifies the differential equations term by term and sums every mode, including repeated nonadjacent rates.

### Binary32 cancellation

Take $N_0=1$, rates $(c,c+1,0)$ with $c=1024$, and $r=8388605/8388608$. Put $x=r^c$, $y=r^{c+1}$. The exact populations $x$, $c(x-y)$ and $1-(c+1)x+cy$ are positive and sum to one. Rounding the exponentials and each operation to binary32, with the terminal expression evaluated left to right, gives **$-1/16384$** for the terminal and **$16383/16384$** for the total. All six witnesses lose conservation. Four have negative terminals. The checker decodes stored words and rounds rational values to nearest with ties to even.

## Native verification and timing

The C11 harness builds independent bounded integer fixtures in memory. It checks 32,771 rows per kernel against a separate reference, tests lengths 0 through 16 with overwrite guards, and injects 502 faults per engine. It compares all output bits, including individual populations and threshold numerators.

- **Reactions.** Synthetic masses obey $m=1000003A-11Z-B$. With $c=1$ and $L=F-I>0$, the NR and relativistic numerators over $2m_X$ are $2LI$ and $F^2-I^2$. The reference uses the recoil split and $L(F+I)$.
- **Chains.** The three unstable rate multiples $(a,b,c)$ permute $(1,2,3)$. For $r=p/d$, $h=d-p$ and $N_0=2wd^3$, the kernel evaluates $(2wp^ad^{3-a},\,wap h[(c-1)d+(3-c)p],\,wabph^2,\,2wh^3)$. The reference evaluates the four partial-fraction sums including the stable pole.

The x86 build selects supported functions by runtime CPU checks. Scalar code is always available. AVX2 processes four 64-bit lanes and AVX-512F processes eight. Bounded signed 32-bit factors widen to exact 64-bit products. Even with faults, mass sums stay below 140 million, $p,d\le1001$ and $w\le101$. The kernels accept only these internal batches.

`make bench` reports median process CPU time per row over seven samples of 2,048 calls on the same 512 rows. Speedup is scalar median divided by engine median. Timings depend on the host. Verification, fixture generation and sanitizer runs are outside the timed loops.

Licensed under [Apache-2.0](LICENSE).
