import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs17
import HalfFilledHubbardU8.Run.Pairs15

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs17 : Data.cert.xsh .m 103 Data.hs17 Data.P17 Data.N17 Data.S17 Data.P18 Data.N18 Data.S18 = true := by decide +kernel

end HalfFilledHubbardU8.Run
