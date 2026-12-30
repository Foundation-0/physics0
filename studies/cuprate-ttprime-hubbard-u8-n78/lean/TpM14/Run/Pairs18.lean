import TpM14.Data.Base
import TpM14.Data.States
import TpM14.Data.Pairs18
import TpM14.Run.Pairs16

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM14.Run
set_option maxRecDepth 1000000

theorem pairs18 : Data.cert.xsh true 56 Data.hs18 Data.P18 Data.N18 Data.S18 Data.P19 Data.N19 Data.S19 = true := by decide +kernel

end Hubbard.TpM14.Run
