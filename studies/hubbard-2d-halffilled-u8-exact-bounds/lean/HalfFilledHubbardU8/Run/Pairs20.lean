import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs20
import HalfFilledHubbardU8.Run.Pairs18

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs20 : Data.cert.xsh .p 9 Data.hs20 Data.P20 Data.N20 Data.S20 Data.P21 Data.N21 Data.S21 = true := by decide +kernel

end HalfFilledHubbardU8.Run
