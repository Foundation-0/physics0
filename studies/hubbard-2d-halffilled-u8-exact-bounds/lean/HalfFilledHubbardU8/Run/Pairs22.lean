import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs22
import HalfFilledHubbardU8.Run.Pairs20

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs22 : Data.cert.xsh .p 18 Data.hs22 Data.P22 Data.N22 Data.S22 Data.P23 Data.N23 Data.S23 = true := by decide +kernel

end HalfFilledHubbardU8.Run
