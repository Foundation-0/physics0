import Hubbard.Data.Base
import Hubbard.Data.States
import Hubbard.Data.Pairs7
import Hubbard.Run.Pairs3

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Run
set_option maxRecDepth 1000000

theorem pairs7 : Data.cert.xsh false 55 Data.hs7 Data.P7 Data.N7 Data.S7 Data.P8 Data.N8 Data.S8 = true := by decide +kernel

end Hubbard.Run
