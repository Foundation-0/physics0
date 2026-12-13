# Integer verifier

`verify.c` builds the native test grid in memory, independently of the Python
code and JSONL files. Runtime CPU checks enable the available target functions.
The test runs every enabled engine, including the scalar fallback. The SIMD
template in `kernels.h` processes four or eight signed 64-bit lanes and calls
the scalar loop for the remainder.

## Six words per row

Write reduced volume, temperature and claimed pressure as `n/d`, `h/k` and
`u/w`. All denominators and `m = 3n - d` are positive.

1. The signed equation-of-state residual is
   `(u n² + 3w d²) m k - 8h w n² d`. The vector code regroups it as
   `u (k n² m) - w (8h n² d - 3k m d²)`. The grid uses `w = k n² m`, so
   a perturbation `du` to the pressure numerator contributes exactly `w du`.
2. The sign of `m² d k - 4h n³` is the isothermal slope sign. A positive
   value means instability. The reference calculation compares the spinodal
   pressure `(3n - 2d)d²/n³` with the true pressure, using strict growth
   in temperature at fixed volume.
3. A second volume `x/y` on the critical isotherm gives the numerator
   `N = 8y x² - (3y² + x²)(3x - y)` of `p - 1` over `x²(3x - y)`.
4. The cubic identity residual `N + 3(x - y)³` must vanish.
5. The sign of `N` must equal the sign of `y - x`. Cases include
   `999/1000`, `1`, `1001/1000` and `1001/1`. The last gives
   `N = -3000000000`, outside signed 32-bit range.
6. The exponent tuple equals `(a,b,g,z)/q` in the order α, β, γ, δ.
   Bits 0 through 5 flag failures of `a = 0`, `2b = q`, `g = q`,
   `z = 3q`, `a + 2b + g = 2q` and `gq = b(z - q)`. The last two
   equations are Rushbrooke and Widom. The expected masks come from a
   table of perturbations, including `(-1,1,1,2)` which satisfies both
   scaling laws.

## Coverage and range

For each of the 122 pairs `1 ≤ n,d ≤ 12` with `3n > d`, the verifier
enumerates all `1 ≤ h,k ≤ 32` and three extra fractions with `k = 4n³`
and `h = d m² + j` for `j = -1, 0, 1`. Each of the 125,294 cases runs
with correct claims and with both pressure and exponents altered.
Every output bit is checked against the reference. Prefix lengths 0–16
also check that all inactive output words keep their sentinel value.
At two positions, one in a vector and one in its tail, 13 input changes
and 384 individual output bit flips give 794 additional faults per engine.

The bounds apply to this closed grid, benchmark and fault probes. The
identity `4n³ - d m² = (n - d)²(4n - d)` implies `k ≤ 6912` and
`h ≤ 6913`. Also `m ≤ 35`, `w < 35 million`, and the sum of the
absolute pressure numerator terms plus one is below 201 million.
The absolute EOS products and their combined magnitude are below
`2 × 201000000 × 35000000`, well inside signed 64 bits.
The spinodal products are below 102 million. The critical volume uses
`x ≤ 1001` and `y ≤ 1000`, so all cubic intermediates have magnitude
below 24 billion. Exponent numerators have magnitude at most 192 and
`q ≤ 64`. All vector multiplies take signed 32-bit factors in the low
halves of 64-bit lanes and return full signed 64-bit products. No product
outside 32-bit range feeds another multiply. AVX-512F alone suffices for
the eight-lane kernel.

## Timings

Pass `--bench` to run the checks and then time the six outputs together.
Each of seven samples rotates engine order, warms the selected kernel,
times 1,024 calls on the same 2,055 rows with the process CPU clock,
and rechecks the final batch. Reported speedup divides the scalar median
time per row by each engine's median. Generation and comparison run
outside the timed interval. These measurements describe a single thread
on a reused batch and depend on the processor and compiler.
