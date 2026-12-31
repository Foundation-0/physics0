import TpP15.Data.Base
import TpP15.Data.States
import TpP15.Data.Pairs3
import TpP15.Run.Pairs1

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpP15.Run
set_option maxRecDepth 1000000

theorem pairs3 : Data.cert.xsh false 20 Data.hs3 Data.P3 Data.N3 Data.S3 Data.P4 Data.N4 Data.S4 = true := by decide +kernel

end Hubbard.TpP15.Run
