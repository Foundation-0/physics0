import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs23
import HalfFilledHubbardU8.Run.Pairs21

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs23 : Data.cert.xsh .p 22 Data.hs23 Data.P23 Data.N23 Data.S23 Data.P24 Data.N24 Data.S24 = true := by decide +kernel

end HalfFilledHubbardU8.Run
