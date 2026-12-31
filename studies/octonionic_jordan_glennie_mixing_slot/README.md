# The sharp Glennie mixing-slot bound

This bundle verifies a sharp bound for a trace built from three matrices in the Albert algebra, the algebra of $3\times3$ Hermitian octonionic matrices. Two Python verifiers reproduce the result with exact arithmetic.

The mixing slot is the fourteen-parameter family $A=F_{12}(ae_1)+F_{23}(b)$, $B=F_{12}(ce_2)+F_{31}(d)$, $C=F_{23}(H)+F_{31}(ee_2)+F_{12}(f)$ with $H=\sum_m h_m e_m$ an arbitrary octonion; $e$ without a subscript is a scalar slot. $Q$ is the trace $\operatorname{Tr}R$ defined in the manuscript, and the unit slice is $a^2+b^2=c^2+d^2=N(H)+e^2+f^2=1$. On that slice the maximum of $|Q|$ over this family is $4/27$.

The trace has eight monomials in fourteen variables and depends on the octonion $H$ only through the squared length of its component outside the quaternion subalgebra. The ordinary trace of the degree-eight Glennie matrix vanishes. Pairing that matrix with $C$ and dividing the trace by six recovers $Q$. [Manuscript](MANUSCRIPT.md)

## Scope and references

Classical inputs: the degree-eight identity $G_8$ separating special from exceptional Jordan algebras is due to C. M. Glennie, "Identities for special Jordan algebras", Journal of Algebra 4 (1966). The Albert algebra $H_3(\mathbb{O})$ and the adjugate and quadratic representation formalism are standard prior work.

The Moufang identities and the cubic norm formulas are also standard; see McCrimmon, "A Taste of Jordan Algebras", and Springer and Veldkamp, "Octonions, Jordan Algebras and Exceptional Groups". This bundle uses the convention $\{X,Y\}=2X\circ Y$ for the Jordan product.

The scope of this bundle is exact symbolic verification, and nothing beyond it: the fourteen-variable mixing-slot polynomial $Q$ and the sharp bound $|Q|\le 4/27$ for this family via a sum of squares with two cubic deficits. Exact equality witnesses live in $\mathbb{Q}(\sqrt2,\sqrt3)$, with rational witnesses on and off the slice.

The constant $4/27$ is sharp for this fourteen-parameter family only; no claim is made about general unit triples in $J_3(\mathbb{O})$. That $G_8$ vanishes for quaternionic $H$ also follows classically, because $H_3(\mathbb{H})$ is special and Glennie's polynomial vanishes on special Jordan algebras.

## What is checked and what is argued

Machine-checked exactly, in both engines: the octonion and Albert algebra axioms, the fully polarised Jordan identity on all 3654 basis triples, and the closed forms of $G_8$ and $Q$ as exact polynomial identities. The full squared bound identity is checked as an exact polynomial equality with its five summands and three slice corrections.

Both engines also check the exact decompositions that reduce each summand's nonnegativity on the slice to sums of squares plus slice equations. The witnesses are fixed input points, verified against the slice equations and their claimed $Q$ values: six saturation witnesses and three rational points on the slice, and 27 further rational points off the slice in the oracle.

Argued in the manuscript prose: the final step from a sum of squares with positive coefficients to nonnegativity over the reals, and the necessity chain from vanishing summands to the equality conditions.

## Reproduce the checks

Use Python 3.10 or later on POSIX. The programs use the standard library.

~~~sh
PYTHONDONTWRITEBYTECODE=1 python3 -I -B verify_bundle.py --root .
sha256sum -c SHA256SUMS.txt
~~~

The bundle check runs both verifiers and the mutation suite. Each verifier rebuilds the exact coefficient data, checks the algebraic bound, and evaluates six saturation witnesses and three rational points on the slice. The independent oracle also evaluates 27 rational points off the slice.

| File | Contents |
| --- | --- |
| [verify_glennie_slot.py](verify_glennie_slot.py) | Sparse matrix multiplication and polarised algebra identities |
| [independent_oracle.py](independent_oracle.py) | Cayley-Dickson doubling, cyclic matrix coordinates, and adjugate identities |
| [mutate_glennie_slot.py](mutate_glennie_slot.py) | Source mutations, certificate edits, crash controls, and guard tests |
| [verify_bundle.py](verify_bundle.py) | Runs the checks and verifies the receipt and file hashes |
| [CERTIFICATES.json](CERTIFICATES.json) | Exact coefficients and witnesses |
| [BUNDLE_RECEIPT.json](BUNDLE_RECEIPT.json) | Counts computed live by the checks |
| [SHA256SUMS.txt](SHA256SUMS.txt) | SHA-256 hashes of the eight other files |

For a mathematics-only run, pass <code>--pure-math</code> to either verifier. This mode keeps the file and source guards and skips digest and certificate comparisons. After an intentional edit, <code>verify_bundle.py --write --root .</code> reruns the checks before regenerating the receipt and manifest.
