import TpM14.Data.Base
import TpM14.Data.States
import TpM14.Data.Pairs2
import TpM14.Run.Pairs0

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM14.Run
set_option maxRecDepth 1000000

theorem pairs2 : Data.cert.xsh false 13 Data.hs2 Data.P2 Data.N2 Data.S2 Data.P3 Data.N3 Data.S3 = true := by decide +kernel

end Hubbard.TpM14.Run
