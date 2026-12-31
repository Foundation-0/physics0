import TpP15.Data.Base
import TpP15.Data.States
import TpP15.Data.Sym
import TpP15.Run.Ward0

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpP15.Run
set_option maxRecDepth 1000000

theorem sym : sloop Data.cert.tab Data.cert.nc Data.sym (stop Data.P25 Data.N25 Data.S25) Data.P24 Data.N24 Data.S24 = true := by decide +kernel

end Hubbard.TpP15.Run
