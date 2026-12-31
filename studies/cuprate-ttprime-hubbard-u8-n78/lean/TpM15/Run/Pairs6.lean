import TpM15.Data.Base
import TpM15.Data.States
import TpM15.Data.Pairs6
import TpM15.Run.Pairs4

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM15.Run
set_option maxRecDepth 1000000

theorem pairs6 : Data.cert.xsh false 43 Data.hs6 Data.P6 Data.N6 Data.S6 Data.P7 Data.N7 Data.S7 = true := by decide +kernel

end Hubbard.TpM15.Run
