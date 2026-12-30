import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Pairs7
import Tp0New.Run.Pairs5

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem pairs7 : Data.cert.xsh false 52 Data.hs7 Data.P7 Data.N7 Data.S7 Data.P8 Data.N8 Data.S8 = true := by decide +kernel

end Hubbard.Tp0New.Run
