import TpP15.Data.Base
import TpP15.Data.States
import TpP15.Data.Pairs17
import TpP15.Run.Pairs15

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.TpP15.Run
set_option maxRecDepth 1000000

theorem pairs17 : Data.cert.xsh true 47 Data.hs17 Data.P17 Data.N17 Data.S17 Data.P18 Data.N18 Data.S18 = true := by decide +kernel

end Hubbard.TpP15.Run
