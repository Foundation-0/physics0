import TpM14.Data.Base
import TpM14.Data.States
import TpM14.Data.Pairs13
import TpM14.Run.Pairs11

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM14.Run
set_option maxRecDepth 1000000

theorem pairs13 : Data.cert.xsh true 14 Data.hs13 Data.P13 Data.N13 Data.S13 Data.P14 Data.N14 Data.S14 = true := by decide +kernel

end Hubbard.TpM14.Run
