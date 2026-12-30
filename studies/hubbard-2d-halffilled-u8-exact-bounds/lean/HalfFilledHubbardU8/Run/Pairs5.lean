import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs5
import HalfFilledHubbardU8.Run.Pairs3

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs5 : Data.cert.xsh .m 21 Data.hs5 Data.P5 Data.N5 Data.S5 Data.P6 Data.N6 Data.S6 = true := by decide +kernel

end HalfFilledHubbardU8.Run
