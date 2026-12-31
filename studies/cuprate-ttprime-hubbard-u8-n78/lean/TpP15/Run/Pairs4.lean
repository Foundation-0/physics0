import TpP15.Data.Base
import TpP15.Data.States
import TpP15.Data.Pairs4
import TpP15.Run.Pairs2

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpP15.Run
set_option maxRecDepth 1000000

theorem pairs4 : Data.cert.xsh false 27 Data.hs4 Data.P4 Data.N4 Data.S4 Data.P5 Data.N5 Data.S5 = true := by decide +kernel

end Hubbard.TpP15.Run
