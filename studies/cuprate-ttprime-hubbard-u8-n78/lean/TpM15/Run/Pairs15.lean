import TpM15.Data.Base
import TpM15.Data.States
import TpM15.Data.Pairs15
import TpM15.Run.Pairs13

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM15.Run
set_option maxRecDepth 1000000

theorem pairs15 : Data.cert.xsh true 29 Data.hs15 Data.P15 Data.N15 Data.S15 Data.P16 Data.N16 Data.S16 = true := by decide +kernel

end Hubbard.TpM15.Run
