import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Pairs21
import Tp0New.Run.Pairs19

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem pairs21 : Data.cert.xsh true 96 Data.hs21 Data.P21 Data.N21 Data.S21 Data.P22 Data.N22 Data.S22 = true := by decide +kernel

end Hubbard.Tp0New.Run
