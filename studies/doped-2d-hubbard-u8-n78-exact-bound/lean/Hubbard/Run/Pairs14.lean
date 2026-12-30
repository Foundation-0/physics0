import Hubbard.Data.Base
import Hubbard.Data.States
import Hubbard.Data.Pairs14
import Hubbard.Run.Pairs10

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Run
set_option maxRecDepth 1000000

theorem pairs14 : Data.cert.xsh true 46 Data.hs14 Data.P14 Data.N14 Data.S14 Data.P15 Data.N15 Data.S15 = true := by decide +kernel

end Hubbard.Run
