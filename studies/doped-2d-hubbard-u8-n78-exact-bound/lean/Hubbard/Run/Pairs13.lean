import Hubbard.Data.Base
import Hubbard.Data.States
import Hubbard.Data.Pairs13
import Hubbard.Run.Pairs9

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Run
set_option maxRecDepth 1000000

theorem pairs13 : Data.cert.xsh true 37 Data.hs13 Data.P13 Data.N13 Data.S13 Data.P14 Data.N14 Data.S14 = true := by decide +kernel

end Hubbard.Run
