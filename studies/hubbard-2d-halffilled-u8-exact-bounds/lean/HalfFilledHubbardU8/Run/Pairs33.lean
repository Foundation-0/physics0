import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs33
import HalfFilledHubbardU8.Run.Pairs31

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs33 : Data.cert.xsh .p 84 Data.hs33 Data.P33 Data.N33 Data.S33 Data.P34 Data.N34 Data.S34 = true := by decide +kernel

end HalfFilledHubbardU8.Run
