import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs0

/-! The kernel evaluates one segment of the certificate. -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs0 : Data.cert.xsh .m 0 Data.hs0 Data.P0 Data.N0 Data.S0 Data.P1 Data.N1 Data.S1 = true := by decide +kernel

end HalfFilledHubbardU8.Run
