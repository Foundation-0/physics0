import TpP15.Data.Base
import TpP15.Data.States
import TpP15.Data.Pairs10
import TpP15.Run.Pairs8

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpP15.Run
set_option maxRecDepth 1000000

theorem pairs10 : Data.cert.xsh false 91 Data.hs10 Data.P10 Data.N10 Data.S10 Data.P11 Data.N11 Data.S11 = true := by decide +kernel

end Hubbard.TpP15.Run
