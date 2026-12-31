import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Sym
import HalfFilledHubbardU8.Run.Ward0

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem sym : sloop Data.cert.tab Data.cert.nc Data.sym (stop Data.P43 Data.N43 Data.S43) Data.P42 Data.N42 Data.S42 = true := by decide +kernel

end HalfFilledHubbardU8.Run
