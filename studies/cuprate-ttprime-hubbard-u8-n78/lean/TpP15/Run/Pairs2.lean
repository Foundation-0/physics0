import TpP15.Data.Base
import TpP15.Data.States
import TpP15.Data.Pairs2
import TpP15.Run.Pairs0

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpP15.Run
set_option maxRecDepth 1000000

theorem pairs2 : Data.cert.xsh false 13 Data.hs2 Data.P2 Data.N2 Data.S2 Data.P3 Data.N3 Data.S3 = true := by decide +kernel

end Hubbard.TpP15.Run
