import TpM14.Data.Base
import TpM14.Data.States
import TpM14.Data.Pairs0

/-! The kernel evaluates one segment of the certificate. -/

namespace Hubbard.TpM14.Run
set_option maxRecDepth 1000000

theorem pairs0 : Data.cert.xsh false 0 Data.hs0 Data.P0 Data.N0 Data.S0 Data.P1 Data.N1 Data.S1 = true := by decide +kernel

end Hubbard.TpM14.Run
