import TpM15.Data.Base
import TpM15.Data.States
import TpM15.Data.Pairs16
import TpM15.Run.Pairs14

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM15.Run
set_option maxRecDepth 1000000

theorem pairs16 : Data.cert.xsh true 38 Data.hs16 Data.P16 Data.N16 Data.S16 Data.P17 Data.N17 Data.S17 = true := by decide +kernel

end Hubbard.TpM15.Run
