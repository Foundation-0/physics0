import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs9
import HalfFilledHubbardU8.Run.Pairs7

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs9 : Data.cert.xsh .m 40 Data.hs9 Data.P9 Data.N9 Data.S9 Data.P10 Data.N10 Data.S10 = true := by decide +kernel

end HalfFilledHubbardU8.Run
