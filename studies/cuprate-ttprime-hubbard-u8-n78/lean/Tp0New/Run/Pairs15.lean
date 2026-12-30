import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Pairs15
import Tp0New.Run.Pairs13

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem pairs15 : Data.cert.xsh true 29 Data.hs15 Data.P15 Data.N15 Data.S15 Data.P16 Data.N16 Data.S16 = true := by decide +kernel

end Hubbard.Tp0New.Run
