import Hubbard.Data.Base
import Hubbard.Data.States
import Hubbard.Data.Sym
import Hubbard.Run.Pairs13

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Run
set_option maxRecDepth 1000000

theorem sym : sloop Data.cert.tab Data.cert.nc Data.sym (stop Data.P18 Data.N18 Data.S18) Data.P17 Data.N17 Data.S17 = true := by decide +kernel

end Hubbard.Run
