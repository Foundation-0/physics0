import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Pairs9
import Tp0New.Run.Pairs7

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem pairs9 : Data.cert.xsh false 75 Data.hs9 Data.P9 Data.N9 Data.S9 Data.P10 Data.N10 Data.S10 = true := by decide +kernel

end Hubbard.Tp0New.Run
