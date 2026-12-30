import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Pairs2
import Tp0New.Run.Pairs0

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem pairs2 : Data.cert.xsh false 13 Data.hs2 Data.P2 Data.N2 Data.S2 Data.P3 Data.N3 Data.S3 = true := by decide +kernel

end Hubbard.Tp0New.Run
