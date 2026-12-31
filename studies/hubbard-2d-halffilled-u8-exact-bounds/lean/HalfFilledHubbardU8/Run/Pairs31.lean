import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs31
import HalfFilledHubbardU8.Run.Pairs29

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs31 : Data.cert.xsh .p 67 Data.hs31 Data.P31 Data.N31 Data.S31 Data.P32 Data.N32 Data.S32 = true := by decide +kernel

end HalfFilledHubbardU8.Run
