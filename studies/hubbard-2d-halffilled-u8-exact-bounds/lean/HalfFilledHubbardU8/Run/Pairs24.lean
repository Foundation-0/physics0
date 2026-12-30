import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs24
import HalfFilledHubbardU8.Run.Pairs22

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs24 : Data.cert.xsh .p 27 Data.hs24 Data.P24 Data.N24 Data.S24 Data.P25 Data.N25 Data.S25 = true := by decide +kernel

end HalfFilledHubbardU8.Run
