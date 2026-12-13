# Integer stencil verifier

Each batch holds 64 independent grids and 64 independent profiles. Each SIMD
lane follows one member of the batch. The inputs come from a fixed sequence in
`verify.c`. No Python code or generated file is linked into the C verifier.

## Periodic MAC grid

On the 8 × 6 torus, store the east face velocity `u`, north face velocity
`v` and center pressure `p` at each index. Write E, W, N and S for shifts,
and x and y for positive integer inverse mesh spacings. The curl lives at the
northeast corner. Each kernel returns three integers per cell.

```text
D = x (u - Wu) + y (v - Sv)
C = x (Ev - v) - y (Nu - u)
A = u x (Ep - p) + v y (Np - p) + p D
```

The reference scatters signed contributions from faces to their two cells
and two corners. For A, the east face contributes `x u Ep` here and its
negative to the east. The north face contributes `y v Np` here and its
negative to the north. This checks the full local adjoint expression even
when its global sum vanishes. Each grid must have zero total D, C and A.
Cases cover general velocities, stream functions with D = 0, gradients with
C = 0 and checkerboard pressure gradients with C = 0 and p D < 0 everywhere.

## Unit-spaced profiles

Use N = 16 intervals and integer viscosity μ. The channel velocity is
`u[j] = a j (N-j) + b j`, including pure Poiseuille and pure Couette cases.
The radial pipe velocity is `u[j] = a (N²-j²)`. The table gives the edge
conductivity T and nodal forcing S for j from 0 to N−1.

| Geometry | Driving gradient G | T[j] | S[0] | S[j] for j > 0 |
| --- | --- | --- | --- | --- |
| Channel | 2 μ a | μ | 0 | G |
| Pipe | 4 μ a | μ (2j+1) | G/4 | 2j G |

The radial weights follow from the annular area per π between half nodes.
The center disk has area π/4. For each outgoing edge the four outputs are

```text
d[j] = u[j+1] - u[j]
F[j] = T[j] d[j]                      shear flux
M[j] = F[j] - F[j-1] + S[j]           momentum, F[-1] = 0
L[j] = F[j] d[j]                      dissipation
W[j] = S[j] u[j]                      pressure work
```

M vanishes at every free node. At the fixed lower channel wall, M[0] is
the reaction F[0]. Direct polynomial differentiation at edge midpoints gives
an independent reference for F and L. Summation by parts with the prescribed
wall speeds gives the additional discrete checks

```text
sum S + F[N-1] = M[0]
sum L = sum W + u[N] F[N-1].
```

The upper channel wall term uses the last **edge** stress. Including half
of the endpoint in the pressure quadrature adds `G u[N]/2` and changes the
wall stress to `F[N-1] - G/2`, preserving the same discrete balance.

## Exact ranges

All arrays and sums use signed 64-bit integers. AVX2 and AVX-512F use
signed 32 × 32 → 64 widening products on the low half of each 64-bit lane.
The following bounds cover the generated inputs and the injected input
faults. The kernels assume this bounded domain.

- Grid scales have absolute value at most 13. Pressure is bounded by
  1,000,000 and velocities and pressure gradients by 26,000,000. Hence D
  and C are bounded by 1,352,000,000 and fit signed 32 bits. The absolute
  sum of all 48 local adjoint contributions is below 2^57.
- Profile magnitudes satisfy |a|, |b| ≤ 32,766 and μ ≤ 31. Thus |u| < 2^24,
  |d| < 2^20, T ≤ 962, |F| < 2^30 and |S| < 2^27. Products for L and W
  have magnitude below 2^51. Sums including the wall term fit 64 bits.

## Checks and timing

On x86, the compiler's runtime CPU feature checks select the available
function pointers. The binary uses per-function targets and always includes
the baseline C path. Other architectures use the baseline. For each path,
`--check` tests every prefix length 1 through 64 on four batches, including
inactive lanes filled with a sentinel. This gives 399,360 cell evaluations
and 133,120 profile node evaluations per path. Each output buffer must match
the independent reference byte for byte.

On the last 63-member prefix, eight lanes span the input families and
include both vector blocks and scalar remainders. Each lane gets a bit flip
in each of eight inputs plus low and high flips in each of seven outputs,
for 176 corruptions per path. For a velocity perturbation δ at node 3 the
verifier also checks the exact three-node momentum response and the energy
defect `δ² (T[2] + T[3]) + δ S[3]`.

`--dump` emits the first scalar batch as `g k i j D C A` then `f k j F M L W`.
The Python verifier reconstructs these 13,312 output integers independently.

`--bench` verifies first. It then reports median process time over seven
samples with rotating path order. Each sample repeats a full batch 4,096
times for MAC or 16,384 times for profiles. Times exclude input generation
and the full output comparison after each sample. Speedup divides baseline
time by the corresponding path time. These are warm-buffer kernel timings.
