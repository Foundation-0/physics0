import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs36
import HalfFilledHubbardU8.Run.Pairs34

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs36 : Data.cert.xsh .t 0 Data.hs36 Data.P36 Data.N36 Data.S36 Data.P37 Data.N37 Data.S37 = true := by decide +kernel

end HalfFilledHubbardU8.Run
