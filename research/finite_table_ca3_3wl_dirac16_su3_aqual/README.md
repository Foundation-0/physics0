# Exact-Q finite-table, CA_3 / 3-WL, Dirac-16, SU(3), and AQUAL verification suite

This directory holds a self-contained exact-arithmetic verification script and its certified results. The script uses only the Python standard library with exact integer and `fractions.Fraction` arithmetic: zero floats, zero int true division, zero negative integer powers, zero bare asserts. It runs 10 checks and 10 adversarial traps, and all of them pass. Verdict: `CERTIFIED_EXACT_RECORD`.

## Reproduce

Run from the repository root:

```
python3 -I -B research/finite_table_ca3_3wl_dirac16_su3_aqual/verify_finite_table_ca3_3wl_dirac16_su3_aqual.py
```

The script prints the full results JSON to stdout. That output is byte-identical to the committed `results.json`. Regenerating `results.json` from stdout leaves the file unchanged.

Determinism was confirmed across three invocation modes, each exiting 0 with 0 bytes on stderr and identical stdout SHA-256 `4778af734e21088b7214f09882c7705acec9805a601298c0efcba160f3cd5f39`:

```
python3 -I -B research/finite_table_ca3_3wl_dirac16_su3_aqual/verify_finite_table_ca3_3wl_dirac16_su3_aqual.py
python3 -I -O -B research/finite_table_ca3_3wl_dirac16_su3_aqual/verify_finite_table_ca3_3wl_dirac16_su3_aqual.py
python3 -I -B -W error research/finite_table_ca3_3wl_dirac16_su3_aqual/verify_finite_table_ca3_3wl_dirac16_su3_aqual.py
```

## Pillar 1: finite tables, ternary relation algebra, CA_3, and 3-WL

Finite-table growth obstruction (check C01, trap T01). Any attempt to build a nonidentity actor from finite tables hits a three-way wall. Well-founded extensional cumulative levels V_1 to V_4 (sizes 1, 2, 4, 16) have automorphism group of order 1 at every level, so any compatible inverse-limit sequence of actors collapses to the identity.

Non-well-founded extensional cycle towers C_2 <- C_4 <- C_8 have automorphism orders 2, 4, 8 and compatibly lift the shift x -> x + 1 to the 2-adic limit, yet they violate foundation and stay strictly bijective. Non-surjective rank shifts L_4 -> L_5 escape bijectivity but immediately break relation-algebra elementarity.

Ternary (NOR, o_3) rigidity versus CA_3 (checks C02, C04, traps T02, T03). In the ternary composition algebra (NOR, o_3), slicewise twin equivalences Q_12 and Q_23 satisfy idempotence and totality across all 256 ternary relations on n = 2, proving unconditional S_3-permutation rigidity for every permutation.

By contrast, the cylindric algebra CA_3 (three variables) breaks transposition rigidity even with all three diagonals fixed: on n = 6 an exact 56-atom homomorphism fixes all diagonals and the 3D-XOR relation while mapping its transpose to the opposite-parity XOR trade. The ternary algebra rejects that trade directly through Q_12 idempotence, and dropping the diagonals breaks the transpose already at n = 2.

Folded Q_4 and live 3-WL on chiral CFI pairs (checks C03, C04, trap T04). The script certifies folded Q_4 is isomorphic to K_{4,4} (16 edges, antipodal bipartition) and runs exact 3-WL support refinement on four 2-WL-blind compact CFI pairs. K_4 (N = 16, treewidth 3) separates in round 1, K_{3,3} (N = 24, treewidth 3) separates in round 1, and Q_3 (N = 32, treewidth 3) separates in round 2.

K_{4,4} (N = 64, treewidth 4, all 262144 triples) stabilizes at 35 identical ternary color sets on both sides and stays fully blind to 3-WL, marking the treewidth cliff between 3-WL and 4-WL.

## Pillar 2: Dirac-16 bilinears, SU(3) positivity, and variational AQUAL

Complete 16-bilinear Dirac algebra (checks C05, C06, traps T05, T06). Entry-by-entry exact verification certifies the Crawford rank-1 projector built from the scalar, vector, tensor, axial-vector, and pseudoscalar bilinears, its Fierz idempotence, and exact spinor recovery up to a global U(1) phase. Flipping the pseudoscalar sign breaks both the projector and idempotence.

The tensor bilinear is reconstructed algebraically from (J, K, S, P), proving those 10 bilinears with 7 independent degrees of freedom minimally generate all 16. Across rational chiral rotations that are blind in (J, K), the pair (S, P) recovers the exact cosine and sine, and the tensor obeys the exact Rainich-Takahashi Hodge-dual rotation.

SU(3) cubic positivity oracle (check C07, trap T07). For any Hermitian 3x3 matrix, exact spectral invariants give c_1 = G, c_2 = G^2/3 - Q_2/4, and c_3 = det = G^3/27 - G Q_2/12 + C_3/12, yielding the three-inequality Descartes positivity wall G >= 0, Q_2 <= (4/3) G^2, C_3 >= G Q_2 - (4/9) G^3.

On the sphere Q_2 = (4/3) G^2 the cubic satisfies C_3 <= (8/9) G^3, with equality only at the rank-1 CP^2 point; strict inequality forces a negative determinant. Six rational witnesses cover all four regimes, including a strictly interior negative-eigenvalue case where c_2 stays positive yet the cubic wall forces det < 0.

Variational AQUAL and covariant tradeoffs (checks C08, C09, C10, traps T08, T09, T10). The exact 1D deep-MOND variational AQUAL Noether stress tensor proves exact momentum conservation dP/dt = 0 for unequal 2-body and 3-body isolated systems, while asymmetric boundary fluxes in a non-conserving setup give a net external force. Non-variational p = 2 leaks momentum (dP/dt = -14).

Spherical scaling certifies p = 1 converges monotonically to flat v^4 = G M a_0 (ratio 1001/1000 at g = 1/1000), whereas p = 2 gives divergent v^4 = (1+g)^2/g and rising v^6 proportional to r.

At 1PN order, scalar-only Brans-Dicke with w = 0 fails light bending (deflection 3/4 of GR), the (1+u)^(-2) metric fails perihelion precession (ratio 5/6), and relativistic completions require tensor-vector-scalar fields with gravitational-wave speed equal to c.

## Files

- `verify_finite_table_ca3_3wl_dirac16_su3_aqual.py`: the exact-Q verification script (stdlib only).
- `results.json`: the certified output, byte-identical to the script stdout.
- `README.md`: this file.
