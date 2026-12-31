import TpM15.Data.Base
import TpM15.Data.States
import TpM15.Data.Pairs13
import TpM15.Run.Pairs11

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM15.Run
set_option maxRecDepth 1000000

theorem pairs13 : Data.cert.xsh true 14 Data.hs13 Data.P13 Data.N13 Data.S13 Data.P14 Data.N14 Data.S14 = true := by decide +kernel

end Hubbard.TpM15.Run
