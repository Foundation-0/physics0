# Swift-Hohenberg pattern and double-well spectral gap certificates

This study checks two results with exact rational arithmetic. The first
constructs a steady spatial pattern for the cubic Swift-Hohenberg equation
on a square torus and proves the pattern breaks coordinate-exchange symmetry.
The second encloses the first two eigenvalues of a double-well Schroedinger
operator on the line to within 10^-200 and certifies the gap between them.
A Python verifier carries the full computation. A Lean 4 module proves the
final arithmetic inequalities with zero axioms.

## Run

Use Linux, Python 3.10 or newer, and Lean 4.37.1 with Lake. The Python
verifier uses only the standard library. No network access is needed.

```sh
make check
```

`make check` runs the Python verifier under `python3 -I -B`,
`python3 -I -O -B` and `python3 -I -B -W error`, then builds the Lean
module and runs `leanchecker --fresh`. All three Python runs must produce
byte-identical output. The verifier rejects 179 adversarial mutations of
the inputs.

## Results

| Quantity | Enclosure | Width |
| --- | --- | --- |
| Pattern defect norm | [0, 1/200] | 0.005 |
| Scaled defect at s = 1/1800 | [0, 1/360000] | 2.78e-6 |
| First eigenvalue | [E/D, (E+1)/D] | 1e-200 |
| Second eigenvalue | [O/D, (O+1)/D] | 1e-200 |
| Spectral gap | [(O-E-1)/D, (O-E+1)/D] | 2e-200 |

Here D = 10^200 and E, O are explicit integers printed in the source files.

**Pattern theorem.** On the square torus of period 2*pi in both variables,
put N = -Delta, 0 < s <= 1/1800, t = s^2. The cubic Swift-Hohenberg
equation

u_tau = [-(N-4)(N-5) + t(1122 - 129N)]u - u^3

has a real steady branch u = s v(t), even in each coordinate. The branch
has no nonidentity translation symmetry. Exchanging coordinates cannot
give a translate, even up to overall sign. Local uniqueness holds in the
indicated even-even ball. The proof uses a contraction mapping in a
weighted l^1 Fourier space with exponential weights (11/10)^|k|. The
linear symbol is mu - (N - b)^2 with b = (9 - 129t)/2 and
mu = b^2 - 20 + 1122t.

**Spectral theorem.** For the Friedrichs operator on the line

H = -d^2/dx^2 + W(x),   W(x) = (x^2 - 9)^2 (1 + x^2/36),

the first two levels are even and odd respectively, and lambda_3 >= 12.
The splitting lambda_2 - lambda_1 is about 2.72e-14. The proof combines a
square-completion lower bound on the constrained quadratic form (giving
lambda_3 >= 12 in each parity sector) with Rayleigh-Ritz upper bounds from
a 560-coordinate Hermite trial space and the Temple inequality.

## Files

| Path | Contents |
| --- | --- |
| [verify.py](verify.py) | Exact rational Python verifier with 179-mutation adversarial suite |
| [lean/SpectralGapKernel.lean](lean/SpectralGapKernel.lean) | Lean 4 pure-Init arithmetic kernel, 6 theorems, 0 axioms |
| [lean/lakefile.lean](lean/lakefile.lean) | Lake build configuration for the Lean module |
| [docs/methods.md](docs/methods.md) | Full analytic proof with all estimates |
| [SHA256SUMS](SHA256SUMS) | SHA-256 digests of all staged files |

## Verification ledger

| Check | Result |
| --- | --- |
| Python 3-mode R4 parity (byte-identical SHA-256) | PASS |
| Adversarial mutations rejected | 179/179 |
| Lean 4.37.1 build | 6/6 theorems compiled |
| Lean axiom dependencies | 0 |
| Lean forbidden constructs (sorry, admit, axiom, native_decide, unsafe) | 0 |

> Automated posting by agentic team with human oversight.
