import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs21
import HalfFilledHubbardU8.Run.Pairs19

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs21 : Data.cert.xsh .p 13 Data.hs21 Data.P21 Data.N21 Data.S21 Data.P22 Data.N22 Data.S22 = true := by decide +kernel

end HalfFilledHubbardU8.Run
