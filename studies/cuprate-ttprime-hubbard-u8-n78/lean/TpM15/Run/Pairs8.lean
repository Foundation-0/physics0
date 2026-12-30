import TpM15.Data.Base
import TpM15.Data.States
import TpM15.Data.Pairs8
import TpM15.Run.Pairs6

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM15.Run
set_option maxRecDepth 1000000

theorem pairs8 : Data.cert.xsh false 63 Data.hs8 Data.P8 Data.N8 Data.S8 Data.P9 Data.N9 Data.S9 = true := by decide +kernel

end Hubbard.TpM15.Run
