import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs27
import HalfFilledHubbardU8.Run.Pairs25

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs27 : Data.cert.xsh .p 43 Data.hs27 Data.P27 Data.N27 Data.S27 Data.P28 Data.N28 Data.S28 = true := by decide +kernel

end HalfFilledHubbardU8.Run
