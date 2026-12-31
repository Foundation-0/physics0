import Hubbard.Data.Base
import Hubbard.Data.States
import Hubbard.Data.Pairs6
import Hubbard.Run.Pairs2

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Run
set_option maxRecDepth 1000000

theorem pairs6 : Data.cert.xsh false 43 Data.hs6 Data.P6 Data.N6 Data.S6 Data.P7 Data.N7 Data.S7 = true := by decide +kernel

end Hubbard.Run
