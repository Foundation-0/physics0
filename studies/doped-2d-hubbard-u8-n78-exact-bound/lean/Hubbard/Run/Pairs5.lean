import Hubbard.Data.Base
import Hubbard.Data.States
import Hubbard.Data.Pairs5
import Hubbard.Run.Pairs1

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Run
set_option maxRecDepth 1000000

theorem pairs5 : Data.cert.xsh false 33 Data.hs5 Data.P5 Data.N5 Data.S5 Data.P6 Data.N6 Data.S6 = true := by decide +kernel

end Hubbard.Run
