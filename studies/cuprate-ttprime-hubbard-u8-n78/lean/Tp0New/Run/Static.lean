import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Run.Ward1

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem okT : Data.cert.okT = true := by decide +kernel
theorem okB0 : Data.cert.okB false = true := by decide +kernel
theorem okB1 : Data.cert.okB true = true := by decide +kernel

/-- the scale is `q l` -/
theorem scale : Data.cert.lam = 1 * 38685626227668133590597632 := by decide +kernel
/-- the weight of the diagonal hopping term is `p l` -/
theorem weight : (Int.ofNat (nat_lit 0) : Int) = (0 : Int) * ((38685626227668133590597632 : Nat) : Int) := by decide +kernel
/-- the segment that adds the diagonal hopping term, `t' = 0` -/
theorem diag : step Data.cert.tab Data.cert.nc (Int.ofNat (nat_lit 0)) [65] (stop Data.P26 Data.N26 Data.S26) 30 Data.P25 Data.N25 Data.S25 = true := by decide +kernel

/-- the final comparison with the exact value of the certificate -/
theorem last : final Data.cert.tab Data.cert.nc Data.cert.lam 4138173705709097433413873 4835703278458516698824704 Data.P26 Data.N26 Data.S26 = true := by decide +kernel

end Hubbard.Tp0New.Run
