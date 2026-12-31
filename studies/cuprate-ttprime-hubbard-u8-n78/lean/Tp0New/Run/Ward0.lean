import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Ward0
import Tp0New.Run.Pairs20

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem ward0 : wloop Data.cert.tab Data.cert.nc Data.ward0 (stop Data.P23 Data.N23 Data.S23) Data.P22 Data.N22 Data.S22 = true := by decide +kernel

end Hubbard.Tp0New.Run
