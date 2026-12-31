import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Pairs14
import Tp0New.Run.Pairs12

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem pairs14 : Data.cert.xsh true 21 Data.hs14 Data.P14 Data.N14 Data.S14 Data.P15 Data.N15 Data.S15 = true := by decide +kernel

end Hubbard.Tp0New.Run
