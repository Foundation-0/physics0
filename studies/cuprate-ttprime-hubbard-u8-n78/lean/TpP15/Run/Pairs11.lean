import TpP15.Data.Base
import TpP15.Data.States
import TpP15.Data.Pairs11
import TpP15.Run.Pairs9

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpP15.Run
set_option maxRecDepth 1000000

theorem pairs11 : Data.cert.xsh true 0 Data.hs11 Data.P11 Data.N11 Data.S11 Data.P12 Data.N12 Data.S12 = true := by decide +kernel

end Hubbard.TpP15.Run
