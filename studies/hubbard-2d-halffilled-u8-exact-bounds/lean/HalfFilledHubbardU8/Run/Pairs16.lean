import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs16
import HalfFilledHubbardU8.Run.Pairs14

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs16 : Data.cert.xsh .m 91 Data.hs16 Data.P16 Data.N16 Data.S16 Data.P17 Data.N17 Data.S17 = true := by decide +kernel

end HalfFilledHubbardU8.Run
