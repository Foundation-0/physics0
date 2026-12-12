# Integer sweeps and enclosure residuals

[The driver](verify.c) constructs a deterministic corpus in C. [The scalar kernels](kernels.c) and [the SIMD kernels](vectors.inc) work across independent systems. Each row has 1,027 active `int64_t` entries and five padding entries. AVX2 handles four systems at a time and AVX-512F handles eight. Both finish three systems with scalar code. CPUID-based runtime dispatch enumerates the supported functions, each compiled for its own instruction set.

## Sweep scaling

For each of six cells let $\mu=m/8$ and $\Delta\tau=t/8$. If the incoming intensity is $a/b$, a kernel writes the following numerator and denominator without division or reduction.

| Scheme | New numerator | New denominator |
| --- | --- | --- |
| Diamond | $(2m-t)a+2tSb$ | $(2m+t)b$ |
| Step | $ma+tSb$ | $(m+t)b$ |

The input ranges are $1\le m\le5$, $1\le t\le12$, $0\le S\le100$ and $1\le I_0\le100$, with $b_0=1$. Since $|2m-t|\le10$ and $2tS\le2400$, induction gives $b_i\le22^i$ and $|a_i|\le200\cdot22^i$ for diamond. The induction step uses $10\cdot200+2400=200\cdot22$. For step, $b_i\le17^i$ and $0<a_i\le100b_i$.

Each multiplicand fits signed 32 bits, including $200\cdot22^5<2^{31}$ before the last update. Both vector kernels use signed widening multiplication and 64-bit addition and subtraction. The final numerator can exceed 32 bits. Its magnitude is at most $200\cdot22^6<2^{35}$. The sign bit of that numerator detects negative intensity because all denominators are positive.

The driver independently checks the collision balance using the face average for diamond and the outgoing face for step. The 6,162 cells include 1,346 negative diamond outputs. All step outputs are positive.

## Enclosure scaling

For each size from 3 through 8, a batch uses symmetric exchange areas $g_{ij}=A_iF_{ij}$, row sums $A_i$, $r_i=(1-\varepsilon_i)/\varepsilon_i$ and $B_i=A_i E_{b,i}$. The generator chooses $J$ first and constructs $B$ from the equilibrium equations. With $D_i=\sum_j g_{ij}J_j$, the outputs are

$$
R_i=(1+r_i)A_iJ_i-r_iD_i-B_i,\qquad
q_i=A_iJ_i-D_i,\qquad Q=\sum_iq_i.
$$

The driver reconstructs $q_i$ from pairwise differences and requires $R_i=A_iJ_i-B_i+r_iq_i=0$ and $Q=0$. Python converts the same inputs to rational physical units and checks the unscaled radiosity equation and $q_i=A_i\varepsilon_i(E_{b,i}-G_i)$ with irradiation $G_i=D_i/A_i$.

Bounds are $0\le g_{ij}\le31$, $1\le A_i\le248$, $0\le r_i\le99999$ and $0\le B_i\le472000000$. Generated radiosities range from 1,000,000 to 1,000,009. A residual fault raises one to 1,100,000. Even then $A_iJ_i$ and $D_i$ are at most 272,800,000. The widest products are below $2^{45}$. These bounds justify the widening operations for this corpus. Longer sweeps and larger inputs require new bounds.

## Checks and timings

`make check` compares output buffers including denominators, sign flags and padding. The driver injects 98 faults per available implementation in vector positions and the scalar tail. One fault preserves every row sum and equilibrium equation while breaking reciprocity on a black row. A separate case forces a nonzero residual above the signed 32-bit limit. `build/verifier --dump` emits all verified cases as JSONL for [independent replay](../certs/native.py).

`make bench` disables compiler auto-vectorisation for the scalar baseline and retains the explicit SIMD intrinsics. Each implementation runs one warm-up and nine timed trials in rotating order with a monotonic clock. A trial repeats a kernel 128 times per size and reads a volatile checksum. Times are medians in microseconds per sweep batch or per set of six enclosure batches. Speedup is the scalar median divided by the corresponding vector median. Timings exclude generation, correctness checks and serialisation.
