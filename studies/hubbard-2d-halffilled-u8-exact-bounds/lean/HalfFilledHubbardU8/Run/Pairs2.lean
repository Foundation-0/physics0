import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Pairs2
import HalfFilledHubbardU8.Run.Pairs0

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem pairs2 : Data.cert.xsh .m 8 Data.hs2 Data.P2 Data.N2 Data.S2 Data.P3 Data.N3 Data.S3 = true := by decide +kernel

end HalfFilledHubbardU8.Run
