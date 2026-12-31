import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs13
import HalfFilledHubbardU8.Run.Pairs11

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs13 : Data.cert.xsh .m 65 Data.hs13 Data.P13 Data.N13 Data.S13 Data.P14 Data.N14 Data.S14 = true := by decide +kernel

end HalfFilledHubbardU8.Run
