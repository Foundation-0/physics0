import Hubbard.Data.Base
import Hubbard.Data.States
import Hubbard.Data.Pairs10
import Hubbard.Run.Pairs6

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Run
set_option maxRecDepth 1000000

theorem pairs10 : Data.cert.xsh true 13 Data.hs10 Data.P10 Data.N10 Data.S10 Data.P11 Data.N11 Data.S11 = true := by decide +kernel

end Hubbard.Run
