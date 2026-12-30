import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs8
import HalfFilledHubbardU8.Run.Pairs6

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs8 : Data.cert.xsh .m 35 Data.hs8 Data.P8 Data.N8 Data.S8 Data.P9 Data.N9 Data.S9 = true := by decide +kernel

end HalfFilledHubbardU8.Run
