# Native checks

Run `make native`, `make sanitize`, `make crosscheck` or `make bench` at the repository root.
The program generates its own integer inputs in blocks of 1,024 rows.
Each column has eight extra 64-bit entries. This offsets successive columns
by one 64-byte cache line relative to a power-of-two stride, reducing cache
set conflicts for all kernels.
It enumerates all 289 representations `a/b` with `1 ≤ b ≤ 17` and `−b < a < b`,
including unreduced ones. Each of the 83,521 ordered pairs `(a/b,c/d)` carries
one four-vector and one scattering event. The events cycle through 224
angle parameters and 961 mass and energy pairs independently of the speed grid.

## Integer equations

For the boost, let `G = b² + a²`, `K = 2ab`, `L = b² − a²`.
The vector kernels use the matrix with diagonal `G` and off-diagonal `−K`.
The scalar kernel transforms `E ± x` by `(b ∓ a)²` and recombines the null
components. Both check the supplied energy numerator, `G² − K² = L²` and
the four-norm after scaling every transformed component by `L`.

For composition, `n = ad + bc` and `h = bd + ac`. Both kernels check the supplied
`n`, positive `h`, and the two identities

```text
h² − n² = L (d² − c²) > 0
(h + n)(b − a)(d − c) = (h − n)(b + a)(d + c) > 0
```

When the inputs are speeds, the second line multiplies the squared Doppler
factors. Positivity fixes the sign of each factor. When they are half-rapidity
parameters, the same equation multiplies the rational Doppler factors directly.
In either reading, the composed parameter is `n/h`.

For scattering, use a nonzero pair `(r,v)` to form the direction
`(C,S)/A = (r² − v², 2rv)/(r² + v²)`. Check `C² + S² = A²`.
Write `m` for target mass and `w` for photon energy. The supplied denominator
`q = mA + w(A − C)` scales the four-vectors to integers.

```text
p  = (mq, 0, 0, 0)
k  = (wq, wq, 0, 0)
k' = mw (A, C, S, 0)
```

With `F = mwA`, the reciprocal shift becomes `m(wq − F) = mw²(A − C)`.
The kernels check the recoil square `(p + k − k')² = (mq)²`. They also
compute `(p + k)²`, `(k − k')²` and `(p − k')²` separately and check that
their sum equals `2(mq)²`.

## Arithmetic bounds

All data and results use signed 64-bit integers. AVX2 and AVX-512F multiply
the signed low 32 bits of each lane to obtain a 64-bit product. Every operand
of those multiplies fits in 32 bits. The bounds below include each one-unit
input mutation.

- `G + |K| ≤ 33²`, `L ≤ 290`, and initial components have magnitude at most
  4,096. Scaled components have magnitude below 2²³. The initial norm has
  magnitude below 2²⁶, and `L² < 2¹⁷`. Even the difference of the two
  scaled norms has magnitude below 2⁴⁹.
- `|h ± n| ≤ 1090` and `|b ± a|, |d ± c| ≤ 33`. The cross-products and
  their difference have magnitude below 2²².
- `|r|, |v| ≤ 7`, `m,w ≤ 31`, `A ≤ 98`, `|C| ≤ 49`, `|S| ≤ 99` and
  `1 ≤ q ≤ 6077`. The scaled target and beam energies are below 190,000.
  Each outgoing photon component has magnitude below 100,000. Even the
  factored recoil expression uses operands smaller than 700,000 in
  magnitude. The squares, products and their sums stay below 2⁴⁴ in magnitude.

These bounds apply to the built-in generator. The kernels have no external
input parser.

## Comparison and timing

On x86, CPU and operating-system feature tests select the first supported
instruction set in the order AVX-512F, AVX2, scalar. Only the vector functions
carry instruction-set targets. Other architectures use the scalar path.
Every available implementation runs in the self-test. Comparison covers all
19 output columns byte for byte, including ten residuals, and the unused
suffix and padding of each column. Tests include every length from 0 through
15. Partial vectors finish in scalar code.

Each implementation receives five separate one-unit input faults in each of
15 positions. Each fault must trip its designated residuals, covering all ten
checks. Corrupted rows must still agree across kernels. A second test flips
each of the 64 bits in each output column in turn. All 1,216 flips must fail
comparison, and every residual flip must also fail the equation check.

`--samples` uses the selected implementation to emit 256 rows at stride 327.
Each line starts with the row index. The next nine fields are scaled boosted
momentum along x, scaled four-norm, `h`, `h² − n²`, the left Doppler product,
`F`, `q²s`, `q²t`, and `q²u`. The ten residuals follow in the order in
[engine.h](engine.h). [reference.py](../reference.py) reconstructs the
transcript independently using fractions.

`--bench` runs the self-test, then times nine rounds with a monotonic clock.
Each round uses a different block, rotates backend order, and warms each
kernel before timing 512 calls on the same 1,024 rows. The reported speedup is
the scalar median time divided by the backend median. Timings cover the
kernel including output stores. Generation, comparisons and dispatch happen
outside the timed loop. The build disables automatic loop vectorization.
