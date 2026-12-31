import TpM14.Data.Base
import TpM14.Data.States
import TpM14.Data.Sym
import TpM14.Run.Ward0

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM14.Run
set_option maxRecDepth 1000000

theorem sym : sloop Data.cert.tab Data.cert.nc Data.sym (stop Data.P25 Data.N25 Data.S25) Data.P24 Data.N24 Data.S24 = true := by decide +kernel

end Hubbard.TpM14.Run
