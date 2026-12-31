import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs7
import HalfFilledHubbardU8.Run.Pairs5

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs7 : Data.cert.xsh .m 30 Data.hs7 Data.P7 Data.N7 Data.S7 Data.P8 Data.N8 Data.S8 = true := by decide +kernel

end HalfFilledHubbardU8.Run
