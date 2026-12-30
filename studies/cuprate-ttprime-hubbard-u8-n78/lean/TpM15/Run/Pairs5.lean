import TpM15.Data.Base
import TpM15.Data.States
import TpM15.Data.Pairs5
import TpM15.Run.Pairs3

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM15.Run
set_option maxRecDepth 1000000

theorem pairs5 : Data.cert.xsh false 35 Data.hs5 Data.P5 Data.N5 Data.S5 Data.P6 Data.N6 Data.S6 = true := by decide +kernel

end Hubbard.TpM15.Run
