import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Pairs4
import Tp0New.Run.Pairs2

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem pairs4 : Data.cert.xsh false 27 Data.hs4 Data.P4 Data.N4 Data.S4 Data.P5 Data.N5 Data.S5 = true := by decide +kernel

end Hubbard.Tp0New.Run
