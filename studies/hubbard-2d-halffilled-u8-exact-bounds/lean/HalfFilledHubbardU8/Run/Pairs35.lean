import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs35
import HalfFilledHubbardU8.Run.Pairs33

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs35 : Data.cert.xsh .p 106 Data.hs35 Data.P35 Data.N35 Data.S35 Data.P36 Data.N36 Data.S36 = true := by decide +kernel

end HalfFilledHubbardU8.Run
