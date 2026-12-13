# Exact fixed-point TMz stencil

The C11 interface is in [yee.h](../csrc/yee.h). Each plane contains
`nx * ny` signed 32-bit integers at offsets `x + nx*y`. The three
planes share a binary scale. For example, with 16 fractional bits,
the integer 65536 represents a physical value of 1. The scale remains
constant throughout the run.

## Update and conservation

Take a unit periodic mesh with `c = 1`, `dt = 1/2` and normalized
permittivity and permeability. At an integer node, store `Ez` at
time `n`, `Hx` half a cell above and `Hy` half a cell to the right,
both at time `n - 1/2`. Write `D+ f = f[i+1] - f[i]` and
`D- f = f[i] - f[i-1]` along the indicated axis. Each step computes

```text
Hx' = Hx - Dy+ Ez / 2
Hy' = Hy + Dx+ Ez / 2
Ez' = Ez + (Dx- Hy' - Dy- Hx') / 2
```

The forward divergence at cell centers changes by
`(Dy+ Dx+ - Dx+ Dy+) Ez / 2 = 0` pointwise. `yee_div` writes the
full signed 64-bit plane `Dx+ Hx + Dy+ Hy`. This also catches
nonzero initial divergence that persists exactly under the update.

## Exactness domain

The memory representation has finite range and resolution. Each update
forms twice the proposed value as a signed 64-bit integer. Even the
electric update has magnitude at most `6 * 2^31` before division.
A value can be stored exactly if the doubled integer is even and lies
between `-2^32` and `2^32 - 2` inclusive. In particular, the test for
`Ez` applies to the combined curl. Its two differences can each be odd.

The packed paths widen four or eight cells per operation. Adding
`2^32` to a doubled value converts the test to checking that only
bits 1 through 32 can be set. A bitwise OR across the step retains
every forbidden bit, including high bits from negative biased values.
For valid cells the low 32 bits after a one-bit logical right shift
give the exact signed result. Scalar tails check the bounds and parity
directly. No wrapped or rounded step is accepted.

Starting with multiples of `2^(2*steps)` is sufficient to guarantee
divisibility throughout a rollout. Each half-update consumes at most
one factor of two. This leaves less headroom for amplitudes, and the
range check still applies. Arbitrarily long rollouts can require more
bits than this kernel provides.

## Calling conventions

- Pass a single flag returned in the `yee_supported()` mask. Each build
  includes the scalar path. On x86 with function target attributes,
  runtime feature checks gate the AVX2 and AVX-512F paths. Define
  `YEE_SCALAR_ONLY` at compile time to omit both. Keep global compiler
  options compatible with the baseline machine.
- Dimensions must be positive and the complete 64-bit divergence array
  must fit within `PTRDIFF_MAX` bytes. Provide suitably aligned arrays
  for their scalar types. Vector loads and stores need no extra alignment
  or row padding. Keep writable arrays disjoint. The caller owns storage
  and is responsible for lengths and overlap.
- A successful call returns `YEE_OK` (0). Zero steps leave all fields
  unchanged. Invalid dimensions, null pointers and identical addresses
  involving a writable plane return `YEE_INVALID` (1). Unavailable or
  combined flags return `YEE_UNSUPPORTED` (2).
- The update operates in place. If it returns `YEE_NUMERIC` (3), discard
  all three planes. A working copy lets callers retain their original
  state on failure.

## Independent checks

The Python oracle computes three new lists with unbounded integer
differences and exact divisibility checks. A separate test embeds these
states in the rational three-component grid with one layer along z.
The C checker in [verify.c](../csrc/verify.c) receives both time levels
and a claimed divergence plane. It clears the factors of two in the
equations and checks each site with signed 64-bit arithmetic. It shares
no stencil implementation with the update paths.

The `tmz` records use the integer initial conditions in
[tmz.py](../src/maxwell/tmz.py) and scale $4^N$ for $N$ steps.
For each completed step, hash the concatenated Hx, Hy and Ez planes
as little-endian signed 32-bit words with SHA-256. Hash the sequence
of those raw 32-byte digests to obtain `history`. Tests compare the
actual fields and full divergence arrays at every step, including
runs with an initially perturbed face.
