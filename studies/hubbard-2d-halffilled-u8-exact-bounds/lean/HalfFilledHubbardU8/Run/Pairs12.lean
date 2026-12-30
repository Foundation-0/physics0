import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs12
import HalfFilledHubbardU8.Run.Pairs10

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs12 : Data.cert.xsh .m 58 Data.hs12 Data.P12 Data.N12 Data.S12 Data.P13 Data.N13 Data.S13 = true := by decide +kernel

end HalfFilledHubbardU8.Run
