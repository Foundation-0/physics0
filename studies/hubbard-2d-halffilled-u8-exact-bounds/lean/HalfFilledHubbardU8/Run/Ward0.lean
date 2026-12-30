import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Data.Ward0
import HalfFilledHubbardU8.Run.Pairs38

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem ward0 : wloop Data.cert.tab Data.cert.nc Data.ward0 (stop Data.P41 Data.N41 Data.S41) Data.P40 Data.N40 Data.S40 = true := by decide +kernel

end HalfFilledHubbardU8.Run
