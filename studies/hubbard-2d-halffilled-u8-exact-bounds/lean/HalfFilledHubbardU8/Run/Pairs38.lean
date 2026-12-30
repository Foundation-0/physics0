import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs38
import HalfFilledHubbardU8.Run.Pairs36

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs38 : Data.cert.xsh .t 13 Data.hs38 Data.P38 Data.N38 Data.S38 Data.P39 Data.N39 Data.S39 = true := by decide +kernel

end HalfFilledHubbardU8.Run
