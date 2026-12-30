import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs11
import HalfFilledHubbardU8.Run.Pairs9

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs11 : Data.cert.xsh .m 52 Data.hs11 Data.P11 Data.N11 Data.S11 Data.P12 Data.N12 Data.S12 = true := by decide +kernel

end HalfFilledHubbardU8.Run
