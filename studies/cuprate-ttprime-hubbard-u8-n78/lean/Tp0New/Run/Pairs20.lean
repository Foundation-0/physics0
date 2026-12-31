import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Pairs20
import Tp0New.Run.Pairs18

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem pairs20 : Data.cert.xsh true 79 Data.hs20 Data.P20 Data.N20 Data.S20 Data.P21 Data.N21 Data.S21 = true := by decide +kernel

end Hubbard.Tp0New.Run
