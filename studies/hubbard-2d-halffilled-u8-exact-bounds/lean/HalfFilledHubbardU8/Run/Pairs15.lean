import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs15
import HalfFilledHubbardU8.Run.Pairs13

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs15 : Data.cert.xsh .m 81 Data.hs15 Data.P15 Data.N15 Data.S15 Data.P16 Data.N16 Data.S16 = true := by decide +kernel

end HalfFilledHubbardU8.Run
