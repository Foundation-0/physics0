import TpM15.Data.Base
import TpM15.Data.States
import TpM15.Data.Pairs17
import TpM15.Run.Pairs15

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM15.Run
set_option maxRecDepth 1000000

theorem pairs17 : Data.cert.xsh true 47 Data.hs17 Data.P17 Data.N17 Data.S17 Data.P18 Data.N18 Data.S18 = true := by decide +kernel

end Hubbard.TpM15.Run
