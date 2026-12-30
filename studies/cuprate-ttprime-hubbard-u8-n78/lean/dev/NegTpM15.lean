import TpM15
/-! Negative controls for the kernel checker: each corrupted statement evaluates to `false` in the kernel. -/
set_option maxRecDepth 1000000
open Hubbard Hubbard.TpM15.Data
/-- the bound cannot be improved by one unit of the numerator -/
theorem neg_claim : final cert.tab cert.nc cert.lam 10269171417025832604750498 12089258196146291747061760 P26 N26 S26 = false := by decide +kernel
/-- without the diagonal hopping segment the claim is not proved -/
theorem neg_no_diag : final cert.tab cert.nc cert.lam 10269171417025832604750499 12089258196146291747061760 P25 N25 S25 = false := by decide +kernel
/-- the opposite sign of `t'` does not lead to the certified state -/
theorem neg_sign : step cert.tab cert.nc (Int.ofNat (nat_lit 9671406556917033397649408)) [65] (stop P26 N26 S26) 30 P25 N25 S25 = false := by decide +kernel
/-- a nearest-neighbour pair (code 1) in place of the diagonal pair (code 65) is rejected -/
theorem neg_bond : step cert.tab cert.nc (Int.negSucc (nat_lit 9671406556917033397649407)) [1] (stop P26 N26 S26) 30 P25 N25 S25 = false := by decide +kernel
/-- the first segment does not lead to the state after the second one -/
theorem neg_segment : cert.xsh false 0 hs0 P0 N0 S0 P2 N2 S2 = false := by decide +kernel
/-- the linear identities are needed -/
theorem neg_ward : wloop cert.tab cert.nc [] (stop P23 N23 S23) P22 N22 S22 = false := by decide +kernel
#print axioms neg_claim
#print axioms neg_no_diag
#print axioms neg_sign
#print axioms neg_bond
#print axioms neg_segment
#print axioms neg_ward
