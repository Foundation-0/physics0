import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs1

/-! The kernel evaluates one segment of the certificate. -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs1 : Data.cert.xsh .m 4 Data.hs1 Data.P1 Data.N1 Data.S1 Data.P2 Data.N2 Data.S2 = true := by decide +kernel

end HalfFilledHubbardU8.Run
