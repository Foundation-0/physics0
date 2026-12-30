import TpM15.Data.Base
import TpM15.Data.States
import TpM15.Data.Pairs3
import TpM15.Run.Pairs1

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM15.Run
set_option maxRecDepth 1000000

theorem pairs3 : Data.cert.xsh false 20 Data.hs3 Data.P3 Data.N3 Data.S3 Data.P4 Data.N4 Data.S4 = true := by decide +kernel

end Hubbard.TpM15.Run
