import TpM14.Data.Base
import TpM14.Data.States
import TpM14.Data.Ward1
import TpM14.Run.Pairs21

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM14.Run
set_option maxRecDepth 1000000

theorem ward1 : wloop Data.cert.tab Data.cert.nc Data.ward1 (stop Data.P24 Data.N24 Data.S24) Data.P23 Data.N23 Data.S23 = true := by decide +kernel

end Hubbard.TpM14.Run
