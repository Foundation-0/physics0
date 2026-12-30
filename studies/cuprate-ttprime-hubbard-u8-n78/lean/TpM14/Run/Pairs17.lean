import TpM14.Data.Base
import TpM14.Data.States
import TpM14.Data.Pairs17
import TpM14.Run.Pairs15

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpM14.Run
set_option maxRecDepth 1000000

theorem pairs17 : Data.cert.xsh true 47 Data.hs17 Data.P17 Data.N17 Data.S17 Data.P18 Data.N18 Data.S18 = true := by decide +kernel

end Hubbard.TpM14.Run
