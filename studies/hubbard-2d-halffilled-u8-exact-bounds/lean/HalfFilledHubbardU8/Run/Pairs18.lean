import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs18
import HalfFilledHubbardU8.Run.Pairs16

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs18 : Data.cert.xsh .p 0 Data.hs18 Data.P18 Data.N18 Data.S18 Data.P19 Data.N19 Data.S19 = true := by decide +kernel

end HalfFilledHubbardU8.Run
