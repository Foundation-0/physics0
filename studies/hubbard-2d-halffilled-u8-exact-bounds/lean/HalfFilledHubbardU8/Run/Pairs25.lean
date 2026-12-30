import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs25
import HalfFilledHubbardU8.Run.Pairs23

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs25 : Data.cert.xsh .p 32 Data.hs25 Data.P25 Data.N25 Data.S25 Data.P26 Data.N26 Data.S26 = true := by decide +kernel

end HalfFilledHubbardU8.Run
