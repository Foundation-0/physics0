import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs6
import HalfFilledHubbardU8.Run.Pairs4

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs6 : Data.cert.xsh .m 25 Data.hs6 Data.P6 Data.N6 Data.S6 Data.P7 Data.N7 Data.S7 = true := by decide +kernel

end HalfFilledHubbardU8.Run
