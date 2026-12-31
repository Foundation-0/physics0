import Hubbard.Data.Base
import Hubbard.Data.States
import Hubbard.Data.Ward0
import Hubbard.Run.Pairs12

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Run
set_option maxRecDepth 1000000

theorem ward0 : wloop Data.cert.tab Data.cert.nc Data.ward0 (stop Data.P17 Data.N17 Data.S17) Data.P16 Data.N16 Data.S16 = true := by decide +kernel

end Hubbard.Run
