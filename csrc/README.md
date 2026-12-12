# Fixed-point kernel API

[`kernels.h`](kernels.h) declares the batch functions. The standalone
[`certify.c`](certify.c) checker has its own input format and arithmetic.

## Build and dispatch

From the repository root, build the shared library and the native self-test.

```sh
mkdir -p build
cc -O3 -std=c11 -Wall -Wextra -Werror -fPIC -shared csrc/kernels.c -o build/libqcert.so
cc -O3 -std=c11 -Wall -Wextra -Werror csrc/kernels.c csrc/selftest.c -o build/selftest
build/selftest
```

On x86 the vector functions use per-function targets where supported.
Keep the translation unit at the baseline ISA. Use `-DQC_SCALAR_ONLY`
to disable the vector functions. Other architectures build the scalar path.
`qc_supported(isa)` returns 1 for a compiled path available on the running
machine and 0 otherwise. Select `QC_SCALAR` (0), `QC_AVX2` (1) or
`QC_AVX512F` (2) explicitly. Vector products process four or eight
independent samples per instruction. The scalar path handles any remainder.

## Arrays and scales

Use C order with component 0 real and component 1 imaginary. The caller
supplies complete, naturally aligned arrays. Output must be disjoint from
both inputs. There is no allocation or global scratch space.

| Argument | Type | Shape |
| --- | --- | --- |
| Kraus operators `ks` | `int32_t` | `[nk][n][n][2]` |
| Input `rho` | `int32_t` | `[n][n][2][batch]` |
| Channel output, transpose input/output, trace input | `int64_t` | `[n][n][2][batch]` |

- `qc_apply` computes the sum of $K_h \rho K_h^\dagger$ with a common
  set of square operators for the entire batch. With $f_K$ and $f_\rho$
  fractional bits on input, interpret the output with $2f_K+f_\rho$
  fractional bits. All arithmetic acts on integer numerators. No shifting,
  rounding or saturation occurs.
- `qc_pt` uses $n=ab$ and basis index $ib+j$. It exchanges the two
  second-factor indices without conjugating the entries.
- `qc_trace` checks every complex trace against `expected + 0i` in the
  input units. For example, 8 fractional bits for operators and 12 for
  normalized densities give an expected output trace of $2^{28}$.
  The caller determines whether the input is a density matrix and the
  operators define a trace-preserving map.

## Bounds and errors

With $m$ operators (`nk`), dimensions satisfy $1\le n\le 9$, $1\le m\le 64$ and
$1\le\mathrm{batch}\le 2^{20}$. Both tensor factors must be positive.
Let $k$ and $r$ denote the maximum absolute **component** of `ks` and
`rho`, respectively. The kernel checks two conservative bounds in sequence.

1. $u=2nkr\le 2^{31}-1$ bounds each component of $K_h\rho$.
   Each dot product sums at most $2n$ real products. Consequently both
   operands of each signed widening multiply fit in 32 bits.
2. $2n\cdot m\cdot ku\le 2^{63}-1$ bounds the second multiplication
   summed over all operators, including each intermediate sum.

For the trace alone, each diagonal component must have magnitude at most
$\lfloor(2^{63}-1)/n\rfloor$. Partial transpose copies arbitrary signed
64-bit entries. A bound can reject an input whose final values would fit
after cancellation. All checks precede output writes.

| Result | Meaning |
| --- | --- |
| `QC_OK` (0) | Success |
| `QC_INVALID` (−1) | Invalid shape, null pointer or overlapping output |
| `QC_UNSUPPORTED` (−2) | Unknown or unavailable ISA |
| `QC_RANGE` (−3) | A component bound failed |
| `QC_MISMATCH` (−4) | A trace differs from the expected value |

The native self-test uses a separate four-index contraction, compares all
tensor factorizations through dimension nine, and alters each trace lane
in turn. It also checks extreme components, overlapping buffers and tails.
