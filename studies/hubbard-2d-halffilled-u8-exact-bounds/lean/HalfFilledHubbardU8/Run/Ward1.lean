import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Ward1
import HalfFilledHubbardU8.Run.Pairs39

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem ward1 : wloop Data.cert.tab Data.cert.nc Data.ward1 (stop Data.P42 Data.N42 Data.S42) Data.P41 Data.N41 Data.S41 = true := by decide +kernel

end HalfFilledHubbardU8.Run
