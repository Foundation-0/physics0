import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Pairs1

/-! The kernel evaluates one segment of the certificate. -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem pairs1 : Data.cert.xsh false 7 Data.hs1 Data.P1 Data.N1 Data.S1 Data.P2 Data.N2 Data.S2 = true := by decide +kernel

end Hubbard.Tp0New.Run
