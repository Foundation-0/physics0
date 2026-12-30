import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Pairs11
import Tp0New.Run.Pairs9

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem pairs11 : Data.cert.xsh true 0 Data.hs11 Data.P11 Data.N11 Data.S11 Data.P12 Data.N12 Data.S12 = true := by decide +kernel

end Hubbard.Tp0New.Run
