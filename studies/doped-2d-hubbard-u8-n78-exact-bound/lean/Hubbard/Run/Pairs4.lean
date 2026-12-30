import Hubbard.Data.Base
import Hubbard.Data.States
import Hubbard.Data.Pairs4
import Hubbard.Run.Pairs0

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Run
set_option maxRecDepth 1000000

theorem pairs4 : Data.cert.xsh false 25 Data.hs4 Data.P4 Data.N4 Data.S4 Data.P5 Data.N5 Data.S5 = true := by decide +kernel

end Hubbard.Run
