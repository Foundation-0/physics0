import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Pairs19
import Tp0New.Run.Pairs17

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem pairs19 : Data.cert.xsh true 66 Data.hs19 Data.P19 Data.N19 Data.S19 Data.P20 Data.N20 Data.S20 = true := by decide +kernel

end Hubbard.Tp0New.Run
