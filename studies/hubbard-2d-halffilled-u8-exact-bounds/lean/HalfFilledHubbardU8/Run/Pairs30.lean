import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs30
import HalfFilledHubbardU8.Run.Pairs28

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs30 : Data.cert.xsh .p 61 Data.hs30 Data.P30 Data.N30 Data.S30 Data.P31 Data.N31 Data.S31 = true := by decide +kernel

end HalfFilledHubbardU8.Run
