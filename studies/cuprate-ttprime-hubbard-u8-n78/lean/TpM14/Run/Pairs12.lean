import TpM14.Data.Base
import TpM14.Data.States
import TpM14.Data.Pairs12
import TpM14.Run.Pairs10

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM14.Run
set_option maxRecDepth 1000000

theorem pairs12 : Data.cert.xsh true 7 Data.hs12 Data.P12 Data.N12 Data.S12 Data.P13 Data.N13 Data.S13 = true := by decide +kernel

end Hubbard.TpM14.Run
