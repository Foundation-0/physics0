import TpM14.Data.Base
import TpM14.Data.States
import TpM14.Data.Pairs21
import TpM14.Run.Pairs19

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM14.Run
set_option maxRecDepth 1000000

theorem pairs21 : Data.cert.xsh true 96 Data.hs21 Data.P21 Data.N21 Data.S21 Data.P22 Data.N22 Data.S22 = true := by decide +kernel

end Hubbard.TpM14.Run
