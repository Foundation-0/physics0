import TpP15.Data.Base
import TpP15.Data.States
import TpP15.Data.Pairs7
import TpP15.Run.Pairs5

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpP15.Run
set_option maxRecDepth 1000000

theorem pairs7 : Data.cert.xsh false 52 Data.hs7 Data.P7 Data.N7 Data.S7 Data.P8 Data.N8 Data.S8 = true := by decide +kernel

end Hubbard.TpP15.Run
