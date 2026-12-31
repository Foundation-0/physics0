import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs34
import HalfFilledHubbardU8.Run.Pairs32

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs34 : Data.cert.xsh .p 93 Data.hs34 Data.P34 Data.N34 Data.S34 Data.P35 Data.N35 Data.S35 = true := by decide +kernel

end HalfFilledHubbardU8.Run
