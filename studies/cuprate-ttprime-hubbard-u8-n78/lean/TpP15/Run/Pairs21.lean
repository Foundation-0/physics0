import TpP15.Data.Base
import TpP15.Data.States
import TpP15.Data.Pairs21
import TpP15.Run.Pairs19

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpP15.Run
set_option maxRecDepth 1000000

theorem pairs21 : Data.cert.xsh true 96 Data.hs21 Data.P21 Data.N21 Data.S21 Data.P22 Data.N22 Data.S22 = true := by decide +kernel

end Hubbard.TpP15.Run
