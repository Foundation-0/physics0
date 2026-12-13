# Integer verification and timing

Each [input row](../data/native.jsonl) is a 23-element array of decimal
integers. The Makefile removes the array delimiters and replaces commas
with spaces. The executable accepts one through 65,536 rows. It checks
field counts, integer conversions, domain limits and every expected answer.

```text
m r k ln ld en ed bn bd em obs zn zd h j d1 d2 l_ok e_ok capture norm det_ok z_ok
```

The first 15 fields are inputs. The benchmark uses exactly the same inputs
and outputs as verification.

| Fields | Meaning | Inclusive bounds |
|---|---|---|
| `m r k` | Mass, radius, geodesic type | 1–32, 1–256, 0–1 |
| `ln ld` | $J=L^2$ | Numerator 0–3,000,000, denominator 1–100,000 |
| `en ed` | Timelike candidate $E^2$ | Same fraction bounds |
| `bn bd` | Independent incoming photon probe $b^2$ | Same fraction bounds |
| `em obs` | Static clock radii | $2m+1$ through 256 |
| `zn zd` | Candidate $(1+z)^2$ | Same fraction bounds |
| `h j` | Ingoing metric entries $g_{rr},g_{vr}$ | −8 through 8 |

Each kernel writes eight signed 64-bit integers per row. For `d1` and `d2`
take the signs of the following expressions, where $d$ is `ld`, $l$ is
`ln` and $A=\kappa m r^2 d$.

$$
\frac{dr^4}{2}V'=A-(r-3m)l,\qquad
\frac{dr^5}{2}V''=-2A+3(r-4m)l.
$$

Both multipliers are positive. Use `d2` as a stability classifier only at
a stationary physical orbit. The remaining fields are independent probes.

- `l_ok` and `e_ok` test the two timelike circular invariants separately by
  cross multiplication, requiring $r>3m$ even when the derivative probe is null.
- `capture` is the sign of $27m^2-b^2$. `norm` is the sign of $2m-r$.
- `det_ok` checks $-f h-j^2=-1$. The ingoing metric has $h=0,j=1$.
- `z_ok` tests $(1+z)^2 f(r_{\rm em})=f(r_{\rm obs})$.

## Arithmetic and dispatch

[engine.c](engine.c) implements a scalar loop, four AVX2 lanes and eight
AVX-512F lanes. Each vector multiply widens signed 32-bit operands to
64 bits inside each 64-bit lane. The largest operand is at most 3,000,000,
including $mr^2\le2{,}097{,}152$. Wide products are added, subtracted or
compared without narrowing. Even six products of the maximum operands sum
to at most $5.4\times10^{13}$. No AVX-512DQ instructions are required.

The binary has a baseline scalar target. On x86 the compiler's runtime
CPU feature checks guard calls to the target-specific functions. Each
vector loop handles its remainder with scalar code. Tests exercise lengths
0 through 16 with guards beyond the last valid output, change every input
field in a known ISCO case, and flip 64 bits individually in each of eight
outputs on eight lanes. XOR and population counts must detect exactly one
changed bit for each such fault. [faults.py](../faults.py) also checks 56
malformed batches and eight in-range wrong answers through the command line.

## Benchmark

`make bench` disables automatic loop vectorisation and leaves explicit
intrinsics enabled. Each of nine rounds rotates the kernel order, warms
each kernel and times repeated calls with a monotonic clock. A round
covers at least one million rows per kernel. The program validates the
result after each timed interval. It reports the median time per row and
the ratio of the scalar median to each kernel median. Parsing, allocation
and verification are excluded. The timings describe repeated passes over
the supplied batch on the current machine.
