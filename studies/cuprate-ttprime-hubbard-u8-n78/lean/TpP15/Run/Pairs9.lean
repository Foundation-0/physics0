import TpP15.Data.Base
import TpP15.Data.States
import TpP15.Data.Pairs9
import TpP15.Run.Pairs7

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpP15.Run
set_option maxRecDepth 1000000

theorem pairs9 : Data.cert.xsh false 75 Data.hs9 Data.P9 Data.N9 Data.S9 Data.P10 Data.N10 Data.S10 = true := by decide +kernel

end Hubbard.TpP15.Run
