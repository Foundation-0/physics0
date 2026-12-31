import Hubbard.Data.Base
import Hubbard.Data.States
import Hubbard.Run.Pairs14

/-! The kernel evaluates one segment of the certificate (the import of another segment only serialises the build). -/

namespace Hubbard.Run
set_option maxRecDepth 1000000

theorem okT : Data.cert.okT = true := by decide +kernel
theorem okB0 : Data.cert.okB false = true := by decide +kernel
theorem okB1 : Data.cert.okB true = true := by decide +kernel

/-- the final comparison with the exact value of the certificate -/
theorem last : final Data.cert.tab Data.cert.nc Data.cert.lam 4178090731359259806605745 4835703278458516698824704 Data.P18 Data.N18 Data.S18 = true := by decide +kernel

end Hubbard.Run
