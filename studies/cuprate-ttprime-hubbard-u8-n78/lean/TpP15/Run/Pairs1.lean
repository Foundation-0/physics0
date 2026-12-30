import TpP15.Data.Base
import TpP15.Data.States
import TpP15.Data.Pairs1

/-! The kernel evaluates one segment of the certificate. -/

namespace Hubbard.TpP15.Run
set_option maxRecDepth 1000000

theorem pairs1 : Data.cert.xsh false 7 Data.hs1 Data.P1 Data.N1 Data.S1 Data.P2 Data.N2 Data.S2 = true := by decide +kernel

end Hubbard.TpP15.Run
