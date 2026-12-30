import Hubbard.Data.Base
import Hubbard.Data.States
import Hubbard.Data.Pairs15
import Hubbard.Run.Pairs11

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Run
set_option maxRecDepth 1000000

theorem pairs15 : Data.cert.xsh true 58 Data.hs15 Data.P15 Data.N15 Data.S15 Data.P16 Data.N16 Data.S16 = true := by decide +kernel

end Hubbard.Run
