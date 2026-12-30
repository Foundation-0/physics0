import Tp0New
/-! Negative controls for the kernel checker: each corrupted statement evaluates to `false` in the kernel. -/
set_option maxRecDepth 1000000
open Hubbard Hubbard.Tp0New.Data
/-- the bound cannot be improved by one unit of the numerator -/
theorem neg_claim : final cert.tab cert.nc cert.lam 4138173705709097433413872 4835703278458516698824704 P26 N26 S26 = false := by decide +kernel
/-- without the symmetry segment the claim is not proved -/
theorem neg_no_sym : final cert.tab cert.nc cert.lam 4138173705709097433413873 4835703278458516698824704 P24 N24 S24 = false := by decide +kernel
/-- a non-zero diagonal hopping, here `t' = 1`, does not lead to the certified state -/
theorem neg_diag : step cert.tab cert.nc (Int.ofNat (nat_lit 38685626227668133590597632)) [65] (stop P26 N26 S26) 30 P25 N25 S25 = false := by decide +kernel
/-- a non-zero change of the nearest-neighbour term (code 1) is rejected -/
theorem neg_bond : step cert.tab cert.nc (Int.ofNat (nat_lit 38685626227668133590597632)) [1] (stop P26 N26 S26) 30 P25 N25 S25 = false := by decide +kernel
/-- the first segment does not lead to the state after the second one -/
theorem neg_segment : cert.xsh false 0 hs0 P0 N0 S0 P2 N2 S2 = false := by decide +kernel
/-- the linear identities are needed -/
theorem neg_ward : wloop cert.tab cert.nc [] (stop P23 N23 S23) P22 N22 S22 = false := by decide +kernel
#print axioms neg_claim
#print axioms neg_no_sym
#print axioms neg_diag
#print axioms neg_bond
#print axioms neg_segment
#print axioms neg_ward
