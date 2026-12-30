import HalfFilledHubbardU8
/-! Negative controls for the kernel checker: each corrupted statement evaluates to `false` in the kernel. -/
set_option maxRecDepth 1000000
open Hubbard HalfFilledHubbardU8.Data
/-- the bound cannot be improved by one unit of the numerator -/
theorem neg_claim_unit : final cert.tab cert.nc cert.lam 41933872420224234341556 75557863725914323419136 P43 N43 S43 = false := by decide +kernel
/-- nor by `10^-6` -/
theorem neg_claim_micro : final cert.tab cert.nc cert.lam 41933796862360508427234 75557863725914323419136 P43 N43 S43 = false := by decide +kernel
/-- positive and negative weights exchanged -/
theorem neg_sign : final cert.tab cert.nc cert.lam 41933872420224234341557 75557863725914323419136 N43 P43 S43 = false := by decide +kernel
/-- the scale of the Hamiltonian doubled -/
theorem neg_scale : final cert.tab cert.nc (2 * cert.lam) 41933872420224234341557 75557863725914323419136 P43 N43 S43 = false := by decide +kernel
/-- without the symmetry segment the claim is not proved -/
theorem neg_no_sym : final cert.tab cert.nc cert.lam 41933872420224234341557 75557863725914323419136 P42 N42 S42 = false := by decide +kernel
/-- the first segment does not lead to the state after the second one -/
theorem neg_segment : cert.xsh .m 0 hs0 P0 N0 S0 P2 N2 S2 = false := by decide +kernel
/-- the first segment read as a segment of the adjoint operators -/
theorem neg_sector : cert.xsh .p 0 hs0 P0 N0 S0 P1 N1 S1 = false := by decide +kernel
/-- the linear identities are needed -/
theorem neg_ward : wloop cert.tab cert.nc [] (stop P41 N41 S41) P40 N40 S40 = false := by decide +kernel
