import TpM14.Data.Base
import TpM14.Data.States
import TpM14.Data.Pairs7
import TpM14.Run.Pairs5

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM14.Run
set_option maxRecDepth 1000000

theorem pairs7 : Data.cert.xsh false 52 Data.hs7 Data.P7 Data.N7 Data.S7 Data.P8 Data.N8 Data.S8 = true := by decide +kernel

end Hubbard.TpM14.Run
