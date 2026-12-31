import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Pairs10
import Tp0New.Run.Pairs8

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem pairs10 : Data.cert.xsh false 91 Data.hs10 Data.P10 Data.N10 Data.S10 Data.P11 Data.N11 Data.S11 = true := by decide +kernel

end Hubbard.Tp0New.Run
