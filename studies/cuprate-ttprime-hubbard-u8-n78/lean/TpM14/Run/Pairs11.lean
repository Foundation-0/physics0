import TpM14.Data.Base
import TpM14.Data.States
import TpM14.Data.Pairs11
import TpM14.Run.Pairs9

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM14.Run
set_option maxRecDepth 1000000

theorem pairs11 : Data.cert.xsh true 0 Data.hs11 Data.P11 Data.N11 Data.S11 Data.P12 Data.N12 Data.S12 = true := by decide +kernel

end Hubbard.TpM14.Run
