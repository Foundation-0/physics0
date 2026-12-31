import TpM15.Data.Base
import TpM15.Data.States
import TpM15.Run.Ward1

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM15.Run
set_option maxRecDepth 1000000

theorem okT : Data.cert.okT = true := by decide +kernel
theorem okB0 : Data.cert.okB false = true := by decide +kernel
theorem okB1 : Data.cert.okB true = true := by decide +kernel

/-- the scale is `q l` -/
theorem scale : Data.cert.lam = 5 * 9671406556917033397649408 := by decide +kernel
/-- the weight of the diagonal hopping term is `p l` -/
theorem weight : (Int.negSucc (nat_lit 9671406556917033397649407) : Int) = (-1 : Int) * ((9671406556917033397649408 : Nat) : Int) := by decide +kernel
/-- the segment that adds the diagonal hopping term, `t' = -1/5` -/
theorem diag : step Data.cert.tab Data.cert.nc (Int.negSucc (nat_lit 9671406556917033397649407)) [65] (stop Data.P26 Data.N26 Data.S26) 30 Data.P25 Data.N25 Data.S25 = true := by decide +kernel

/-- the final comparison with the exact value of the certificate -/
theorem last : final Data.cert.tab Data.cert.nc Data.cert.lam 10269171417025832604750499 12089258196146291747061760 Data.P26 Data.N26 Data.S26 = true := by decide +kernel

end Hubbard.TpM15.Run
