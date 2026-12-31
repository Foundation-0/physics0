import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs4
import HalfFilledHubbardU8.Run.Pairs2

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs4 : Data.cert.xsh .m 17 Data.hs4 Data.P4 Data.N4 Data.S4 Data.P5 Data.N5 Data.S5 = true := by decide +kernel

end HalfFilledHubbardU8.Run
