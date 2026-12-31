import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs10
import HalfFilledHubbardU8.Run.Pairs8

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs10 : Data.cert.xsh .m 46 Data.hs10 Data.P10 Data.N10 Data.S10 Data.P11 Data.N11 Data.S11 = true := by decide +kernel

end HalfFilledHubbardU8.Run
