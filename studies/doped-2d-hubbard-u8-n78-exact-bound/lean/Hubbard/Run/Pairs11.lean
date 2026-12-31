import Hubbard.Data.Base
import Hubbard.Data.States
import Hubbard.Data.Pairs11
import Hubbard.Run.Pairs7

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Run
set_option maxRecDepth 1000000

theorem pairs11 : Data.cert.xsh true 20 Data.hs11 Data.P11 Data.N11 Data.S11 Data.P12 Data.N12 Data.S12 = true := by decide +kernel

end Hubbard.Run
