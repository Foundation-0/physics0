import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Pairs13
import Tp0New.Run.Pairs11

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem pairs13 : Data.cert.xsh true 14 Data.hs13 Data.P13 Data.N13 Data.S13 Data.P14 Data.N14 Data.S14 = true := by decide +kernel

end Hubbard.Tp0New.Run
