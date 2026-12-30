import Tp0New.Data.Base
import Tp0New.Data.States
import Tp0New.Data.Ward1
import Tp0New.Run.Pairs21

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Tp0New.Run
set_option maxRecDepth 1000000

theorem ward1 : wloop Data.cert.tab Data.cert.nc Data.ward1 (stop Data.P24 Data.N24 Data.S24) Data.P23 Data.N23 Data.S23 = true := by decide +kernel

end Hubbard.Tp0New.Run
