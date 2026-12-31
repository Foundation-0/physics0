import Hubbard.Data.Base
import Hubbard.Data.States
import Hubbard.Data.Pairs8
import Hubbard.Run.Pairs4

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Run
set_option maxRecDepth 1000000

theorem pairs8 : Data.cert.xsh true 0 Data.hs8 Data.P8 Data.N8 Data.S8 Data.P9 Data.N9 Data.S9 = true := by decide +kernel

end Hubbard.Run
