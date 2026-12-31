import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs29
import HalfFilledHubbardU8.Run.Pairs27

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs29 : Data.cert.xsh .p 54 Data.hs29 Data.P29 Data.N29 Data.S29 Data.P30 Data.N30 Data.S30 = true := by decide +kernel

end HalfFilledHubbardU8.Run
