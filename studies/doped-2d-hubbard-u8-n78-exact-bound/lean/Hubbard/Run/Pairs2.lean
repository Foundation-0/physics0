import Hubbard.Data.Base
import Hubbard.Data.States
import Hubbard.Data.Pairs2

/-! The kernel evaluates one segment of the certificate. -/

namespace Hubbard.Run
set_option maxRecDepth 1000000

theorem pairs2 : Data.cert.xsh false 12 Data.hs2 Data.P2 Data.N2 Data.S2 Data.P3 Data.N3 Data.S3 = true := by decide +kernel

end Hubbard.Run
