import TpP15.Data.Base
import TpP15.Data.States
import TpP15.Data.Pairs14
import TpP15.Run.Pairs12

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpP15.Run
set_option maxRecDepth 1000000

theorem pairs14 : Data.cert.xsh true 21 Data.hs14 Data.P14 Data.N14 Data.S14 Data.P15 Data.N15 Data.S15 = true := by decide +kernel

end Hubbard.TpP15.Run
