import TpP15.Data.Base
import TpP15.Data.States
import TpP15.Data.Ward0
import TpP15.Run.Pairs20

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpP15.Run
set_option maxRecDepth 1000000

theorem ward0 : wloop Data.cert.tab Data.cert.nc Data.ward0 (stop Data.P23 Data.N23 Data.S23) Data.P22 Data.N22 Data.S22 = true := by decide +kernel

end Hubbard.TpP15.Run
