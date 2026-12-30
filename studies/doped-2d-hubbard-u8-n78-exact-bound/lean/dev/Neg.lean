import Hubbard
/-! Negative controls for the kernel checker: each corrupted statement evaluates to `false` in the kernel. -/
set_option maxRecDepth 1000000
open Hubbard Hubbard.Data
/-- the bound cannot be improved by one unit of the numerator -/
theorem neg_claim : final cert.tab cert.nc cert.lam 4178090731359259806605744 4835703278458516698824704 P18 N18 S18 = false := by decide +kernel
/-- one unit moved in the accumulator of the unit class -/
theorem neg_state : final cert.tab cert.nc cert.lam 4178090731359259806605745 4835703278458516698824704 (P18 + 1) N18 S18 = false := by decide +kernel
/-- the first segment does not lead to the state after the second one -/
theorem neg_segment : cert.xsh false 0 hs0 P0 N0 S0 P2 N2 S2 = false := by decide +kernel
/-- the first segment does not start from the state after the first one -/
theorem neg_start : cert.xsh false 0 hs0 P1 N1 S1 P1 N1 S1 = false := by decide +kernel
/-- the linear identities are needed -/
theorem neg_ward : wloop cert.tab cert.nc [] (stop P17 N17 S17) P16 N16 S16 = false := by decide +kernel
/-- hints of another segment are rejected -/
theorem neg_hints : cert.xsh false 0 hs1 P0 N0 S0 P1 N1 S1 = false := by decide +kernel
#print axioms neg_claim
#print axioms neg_segment
