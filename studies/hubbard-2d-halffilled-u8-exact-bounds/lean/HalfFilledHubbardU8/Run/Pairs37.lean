import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs37
import HalfFilledHubbardU8.Run.Pairs35

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs37 : Data.cert.xsh .t 6 Data.hs37 Data.P37 Data.N37 Data.S37 Data.P38 Data.N38 Data.S38 = true := by decide +kernel

end HalfFilledHubbardU8.Run
