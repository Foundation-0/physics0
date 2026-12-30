import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs26
import HalfFilledHubbardU8.Run.Pairs24

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs26 : Data.cert.xsh .p 37 Data.hs26 Data.P26 Data.N26 Data.S26 Data.P27 Data.N27 Data.S27 = true := by decide +kernel

end HalfFilledHubbardU8.Run
