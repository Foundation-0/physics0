import TpM14.Data.Base
import TpM14.Data.States
import TpM14.Data.Pairs5
import TpM14.Run.Pairs3

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM14.Run
set_option maxRecDepth 1000000

theorem pairs5 : Data.cert.xsh false 35 Data.hs5 Data.P5 Data.N5 Data.S5 Data.P6 Data.N6 Data.S6 = true := by decide +kernel

end Hubbard.TpM14.Run
