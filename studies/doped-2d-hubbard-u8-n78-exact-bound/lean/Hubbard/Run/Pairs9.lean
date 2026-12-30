import Hubbard.Data.Base
import Hubbard.Data.States
import Hubbard.Data.Pairs9
import Hubbard.Run.Pairs5

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Run
set_option maxRecDepth 1000000

theorem pairs9 : Data.cert.xsh true 7 Data.hs9 Data.P9 Data.N9 Data.S9 Data.P10 Data.N10 Data.S10 = true := by decide +kernel

end Hubbard.Run
