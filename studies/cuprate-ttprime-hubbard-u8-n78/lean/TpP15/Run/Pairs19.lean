import TpP15.Data.Base
import TpP15.Data.States
import TpP15.Data.Pairs19
import TpP15.Run.Pairs17

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpP15.Run
set_option maxRecDepth 1000000

theorem pairs19 : Data.cert.xsh true 66 Data.hs19 Data.P19 Data.N19 Data.S19 Data.P20 Data.N20 Data.S20 = true := by decide +kernel

end Hubbard.TpP15.Run
