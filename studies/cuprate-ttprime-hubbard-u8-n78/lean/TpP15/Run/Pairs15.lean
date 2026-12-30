import TpP15.Data.Base
import TpP15.Data.States
import TpP15.Data.Pairs15
import TpP15.Run.Pairs13

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpP15.Run
set_option maxRecDepth 1000000

theorem pairs15 : Data.cert.xsh true 29 Data.hs15 Data.P15 Data.N15 Data.S15 Data.P16 Data.N16 Data.S16 = true := by decide +kernel

end Hubbard.TpP15.Run
