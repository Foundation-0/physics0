import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs19
import HalfFilledHubbardU8.Run.Pairs17

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs19 : Data.cert.xsh .p 5 Data.hs19 Data.P19 Data.N19 Data.S19 Data.P20 Data.N20 Data.S20 = true := by decide +kernel

end HalfFilledHubbardU8.Run
