import TpP15.Data.Base
import TpP15.Data.States
import TpP15.Data.Pairs18
import TpP15.Run.Pairs16

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpP15.Run
set_option maxRecDepth 1000000

theorem pairs18 : Data.cert.xsh true 56 Data.hs18 Data.P18 Data.N18 Data.S18 Data.P19 Data.N19 Data.S19 = true := by decide +kernel

end Hubbard.TpP15.Run
