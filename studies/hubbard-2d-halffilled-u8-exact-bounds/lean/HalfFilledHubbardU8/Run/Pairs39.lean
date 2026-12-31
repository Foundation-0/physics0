import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs39
import HalfFilledHubbardU8.Run.Pairs37

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs39 : Data.cert.xsh .t 21 Data.hs39 Data.P39 Data.N39 Data.S39 Data.P40 Data.N40 Data.S40 = true := by decide +kernel

end HalfFilledHubbardU8.Run
