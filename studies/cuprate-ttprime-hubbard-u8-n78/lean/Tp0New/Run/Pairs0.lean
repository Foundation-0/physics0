import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Pairs0

/-! The kernel evaluates one segment of the certificate. -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem pairs0 : Data.cert.xsh false 0 Data.hs0 Data.P0 Data.N0 Data.S0 Data.P1 Data.N1 Data.S1 = true := by decide +kernel

end Hubbard.Tp0New.Run
