import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Pairs12
import Tp0New.Run.Pairs10

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem pairs12 : Data.cert.xsh true 7 Data.hs12 Data.P12 Data.N12 Data.S12 Data.P13 Data.N13 Data.S13 = true := by decide +kernel

end Hubbard.Tp0New.Run
