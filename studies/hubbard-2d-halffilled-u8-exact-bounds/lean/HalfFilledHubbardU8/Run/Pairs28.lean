import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs28
import HalfFilledHubbardU8.Run.Pairs26

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs28 : Data.cert.xsh .p 49 Data.hs28 Data.P28 Data.N28 Data.S28 Data.P29 Data.N29 Data.S29 = true := by decide +kernel

end HalfFilledHubbardU8.Run
