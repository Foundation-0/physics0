import TpM14.Data.Base
import TpM14.Data.States
import TpM14.Data.Pairs4
import TpM14.Run.Pairs2

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM14.Run
set_option maxRecDepth 1000000

theorem pairs4 : Data.cert.xsh false 27 Data.hs4 Data.P4 Data.N4 Data.S4 Data.P5 Data.N5 Data.S5 = true := by decide +kernel

end Hubbard.TpM14.Run
