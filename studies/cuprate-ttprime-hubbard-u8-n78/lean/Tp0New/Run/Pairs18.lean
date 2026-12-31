import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Pairs18
import Tp0New.Run.Pairs16

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem pairs18 : Data.cert.xsh true 56 Data.hs18 Data.P18 Data.N18 Data.S18 Data.P19 Data.N19 Data.S19 = true := by decide +kernel

end Hubbard.Tp0New.Run
