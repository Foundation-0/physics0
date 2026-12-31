import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Pairs3
import Tp0New.Run.Pairs1

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem pairs3 : Data.cert.xsh false 20 Data.hs3 Data.P3 Data.N3 Data.S3 Data.P4 Data.N4 Data.S4 = true := by decide +kernel

end Hubbard.Tp0New.Run
