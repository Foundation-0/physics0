import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs32
import HalfFilledHubbardU8.Run.Pairs30

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs32 : Data.cert.xsh .p 75 Data.hs32 Data.P32 Data.N32 Data.S32 Data.P33 Data.N33 Data.S33 = true := by decide +kernel

end HalfFilledHubbardU8.Run
