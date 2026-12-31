import Hubbard.Data.Base
import Hubbard.Data.States
import Hubbard.Data.Pairs12
import Hubbard.Run.Pairs8

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Run
set_option maxRecDepth 1000000

theorem pairs12 : Data.cert.xsh true 28 Data.hs12 Data.P12 Data.N12 Data.S12 Data.P13 Data.N13 Data.S13 = true := by decide +kernel

end Hubbard.Run
