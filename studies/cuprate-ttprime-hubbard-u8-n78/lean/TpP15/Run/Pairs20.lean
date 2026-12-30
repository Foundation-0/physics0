import TpP15.Data.Base
import TpP15.Data.States
import TpP15.Data.Pairs20
import TpP15.Run.Pairs18

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpP15.Run
set_option maxRecDepth 1000000

theorem pairs20 : Data.cert.xsh true 79 Data.hs20 Data.P20 Data.N20 Data.S20 Data.P21 Data.N21 Data.S21 = true := by decide +kernel

end Hubbard.TpP15.Run
