import HalfFilledHubbardU8.Data.Base
import HalfFilledHubbardU8.Data.States
import HalfFilledHubbardU8.Run.Ward1

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace HalfFilledHubbardU8.Run
open Hubbard
set_option maxRecDepth 1000000

theorem okT : Data.cert.okT = true := by decide +kernel
theorem okB0 : Data.cert.okB .m = true := by decide +kernel
theorem okB1 : Data.cert.okB .p = true := by decide +kernel
theorem okB2 : Data.cert.okB .t = true := by decide +kernel

/-- the final comparison with the exact value of the certificate -/
theorem last : final Data.cert.tab Data.cert.nc Data.cert.lam 41933872420224234341557 75557863725914323419136 Data.P43 Data.N43 Data.S43 = true := by decide +kernel

end HalfFilledHubbardU8.Run
