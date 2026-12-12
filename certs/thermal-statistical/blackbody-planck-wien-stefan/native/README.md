# Native checks

The C program constructs its inputs independently of the JSON files. It
enumerates 4,092 frequencies `x = i/820` for `1 ≤ i ≤ 4092` and the four
peak endpoints. The derivative exponent `m` is 3 or 5, chosen
so that `x ≤ m`. Each row uses exact rational arithmetic to sum through
degree 32 and to bound the omitted sum by term 33 divided by `1 − x/34`.
Rounding the lower bound down and the upper bound up at scale `D = 10^7`
gives `L/D < exp(x) < H/D`.

For `x = p/q`, each implementation checks `D < L < H` and computes four
signed margins.

| Margin | Meaning |
| --- | --- |
| `L + D − H` | Positive implies the upper bound for Wien lies below the lower bound for Planck. |
| `q(L − D) − pD` | Positive implies the upper bound for Planck lies below Rayleigh–Jeans. |
| `(mq − p)L − mqD` | Positive implies a rising spectrum in the dimensionless variable. |
| `(mq − p)H − mqD` | Negative implies a falling spectrum in that variable. |

Each derivative sign must agree with the corresponding side of the
proposed bracket. Both endpoints are tested directly. The proof of a
unique positive root gives the expected signs for the rest of the grid.

The state batch enumerates `T₁,T₂ ∈ {1,…,16}` and `b,r ∈ {1,…,4}`.
It sets `a = 3b`, `V₁ = r T₂³` and `V₂ = r T₁³`. The four residuals are
`3P − u`, `3TS − 4U`, `U + PV − TS` at state one and `V₁T₁³ − V₂T₂³`.

## Arithmetic limits

Packed products multiply two signed 32-bit factors into a signed 64-bit
lane. The C implementation checks the exponential bounds before use.
Even with injected faults, `L,H ≤ 2³¹ − 1`, `0 ≤ mq − p ≤ mq ≤ 5·10⁷`
and `p+q ≤ 6·10⁷`. Each spectral product is below `2⁵⁷`. For state inputs
including faults, temperatures are at most 17, volumes at most 16,385, pressures
at most 262,145 and entropies at most `2³⁰ + 1`. Each factor fits.
Energy can exceed 32 bits. The kernels use full-width additions and shifts to
form its multiples, and every intermediate magnitude is below `2³⁷`.
No 64-bit vector multiply extension is needed.

## Checks and timing

The scalar, AVX2 and AVX-512F kernels have separate arithmetic bodies.
Each produces four signed 64-bit values and a decision bitset per row.
Runtime CPU checks gate execution of each instruction set. The verifier
compares all output bytes on clean and corrupt batches. It checks the
decision bits against the expected identities and signs.

There are four spectral faults per row, four extra shifts of the peak
intervals that reverse the signs, four exact zero-margin derivative tests
and eight single-field changes per state pair. These yield 49,160
rejected rows per engine.

`--bench` runs verification first. It reports the median nanoseconds per
row over nine timed samples of 512 batch calls, rotating engine order.
Each call writes the complete result arrays. Input preparation, exact
rational enclosure and result comparisons are outside the timed region.
Speedup divides the scalar median by the corresponding vector median.
