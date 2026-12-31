# Handedness in rational molecular point clouds

## Question and scope

Can an invariant distinguish a configuration from its inversion after averaging over proper rotations? Yes, when its parity is odd and its value is nonzero. On 14 synthetic pairs, a distance flow tied on every pair. Three centered odd channels, selected by geometry class before scoring, separated all pairs. The degree seven witness addresses a separate question about a marked origin.

Known results and mechanisms carry the tag `N0`. The tag `N1_prov` denotes the present exact benchmark, explicit sign comparison and numerical experiment. The degree bounds and corrected coefficient were supplied as mathematical reference. All coordinate fixtures are exact rationalized benchmark geometries embedded in this self-contained bundle for deterministic exact-rational verification. We claim no discovery priority for them. This is a clean-room derivation using synthetic geometry, without training, structural measurements or biological predictions.

## A. An averaged conditional velocity (`N0`)

Let d be the sorted list of squared edge lengths and let W be the sum over edges of the fourth power of the first component of a uniformly rotated edge, averaged using normalized Haar measure on SO(3). A unit direction has uniform first component on [-1,1] by the spherical area element. Its fourth moment is 1/5, so W = sum(d_i^2)/5. Along the conditional scalar interpolation s(t) = t W from zero, the matching velocity is ds/dt = W. The implementation feeds only d to this velocity. This is an exact rotation average with angular momentum zero and coordinate degree four.

Every orthogonal transformation preserves d. Any scalar function of these data, including any further average, agrees on a mirror pair. More generally a rank l homogeneous harmonic acquires the sign (-1)^l under inversion. Products of even total degree retain their sign. A deterministic binary prediction assigns the same class to both members with identical features. One of two is correct on each balanced pair. This argument needs no assumption about the distribution of conformations. Proper rotation averaging alone preserves an invariant odd scalar, whereas averaging it over both components of O(3) cancels it. No conclusion follows here for a general equivariant vector velocity with access to coordinates.

## B. Exact channels (`N1_prov` for the combined test)

For each z in a cloud define A_j(z) = sum_x x (x dot z)^j. Write [a,b,c] for the oriented volume a dot (b cross c). Our scalar channels are

* S7 = sum_z |z|^2 [A_0(z), A_1(z), z] at the given origin.
* S9 = sum_z [A_1(z), A_2(z), z] after subtracting the arithmetic centroid.
* S13 = -sum_z [A_2(z), A_3(z), z] / 1152 after the same centering.

Repeated point indices are allowed. Relabeling permutes summands. The vectors transform by the same orthogonal matrix as z, so every term acquires its determinant. Counting coordinate factors gives the indicated degrees. Translation leaves the centered versions unchanged. S9 is a raw moment contraction and need not equal a pure harmonic contraction on a general cloud. A nonzero centered value excludes an improper symmetry. These tests are sufficient witnesses and can vanish on chiral inputs.

For marked points put B_k = sum_i w_i^k (x_i - mean(X)) and use [B_1,B_2,B_3]. Weights 1, 2, 4, 7 in order N, C_alpha, C, C_beta are synthetic labels. They move with their points. Their degree three witness lies outside the unlabeled theorem. The weighted slot is stored as zero when labels are absent. S9 is used for all other chiral four-point and backbone cases, S13 for the twelve-point orbits. All unmarked channels are evaluated on all samples. Control status selects no vanishing formula. Each computed odd value is required to vanish on the controls.

### Why the first odd degrees are seven and nine

An orbit sum of monomials in n points is a sum over distinct indices up to a multiplicity. Expand the product of the corresponding one-point power sums and subtract terms with repeated indices. Induction on the number of distinct indices therefore generates the permutation invariant subalgebra from the power sums. The degree k generator space is Sym^k of the vector representation. On centered inputs all linear generators vanish. Centering is an equivariant linear substitution and represents any translation invariant polynomial without raising degree.

Lift a homogeneous invariant to the free graded algebra on these generators and average the lift over SO(3). Averaging commutes with evaluation, so relations for finite n can only reduce the possible dimensions. For rotations around one axis the vector weights are +1, -1, 0. Thus for every a,b,c >= 0 with k = a+b+c >= r include one factor 1/(1-t^k z^(a-b)), with r = 1 or 2. In any integer spin l, weights -l through l occur once each. Extracting weight zero minus weight one isolates the scalar multiplicity. This gives the following upper bounds for degrees 0 through 9.

| Free generators | Multiplicities |
|---|---|
| All | [1, 0, 2, 0, 7, 0, 23, 3, 77, 32] |
| Linear omitted | [1, 0, 1, 0, 3, 0, 8, 0, 22, 4] |

The zero entries rule out odd degrees 1, 3, 5 and additionally 7 after centering, for every n. At n = 4 the origin example gives S7 = -999/1, and the centered disphenoid gives S9 = 6451200/1. Both scale with the claimed power under doubling. A fixed origin can supply extra information. For example, a triangle lies in an affine plane and is achiral even if that plane misses the origin. Our triangle has centroid zero, so reflection in its plane fixes it and all three channels vanish.

### Rational spin matrices and the identity

For q = (w,v), let R(q)x = (w^2-v dot v)x + 2v(v dot x) + 2w(v cross x). This is quaternion conjugation by q with the conjugate on the right. Multiplication composes the maps. At unit norm the maps are proper rotations and q and -q agree. For each l from 1 to 4 use the real harmonic basis determined by monomial data x^(l-j-k)y^j z^k with k = 0 then 1 and j increasing. Extend data at each z power k to k+2 by applying minus the transverse Laplacian divided by (k+1)(k+2). This terminates by degree, gives zero Laplacian and accounts for 2l+1 independent components.

Let H be the column of these basis functions. Substitution gives H(Rx) = D^l(q) H(x) by harmonicity and uniqueness of the data. This evaluation convention realizes the Wigner representation in a rational, generally nonorthonormal basis. Every coefficient is homogeneous of degree 2l in q by substitution. There are no square roots. Composition follows by evaluation on x. At identity the matrix is exactly the identity and all derivatives are polynomial. The independent check uses the closed expansion of the transverse Laplacian. It evaluates each identity on the triangle of integer nodes (i,j,1) with i+j <= l. This determines all coefficients since the falling factorial basis in x,y is triangular there and the polynomial is homogeneous.

Put u = (3-tr R)/4 = sin^2(theta/2). For theta below pi, k = vee(R-R^T)/(1+tr R) equals v/w, since numerator and denominator are 4wv and 4w^2. Here vee takes entries 32, 13, 21 using one-based indices. The denominator is at least 1 on 0 <= u <= 3/4. For log R the multiplier of (R-R^T)/2 is f = theta/sin(theta). Differentiation gives 2u(1-u)f' + (1-2u)f = 1. Starting at 1 the coefficients obey a_j/a_(j-1) = 2j/(2j+1). Match qf-p through degree 2m for equal numerator and denominator degree m. Coefficients below are in ascending order.

| m | p | q | minimum q | first residual coefficient |
|---|---|---|---|---|
| 1 | 1/1, -2/15 | 1/1, -4/5 | 2/5 | 16/525 |
| 2 | 1/1, -2/3, 8/315 | 1/1, -4/3, 8/21 | 3/14 | 128/72765 |

The affine derivatives of both denominators are negative at both endpoints. The minima occur at 3/4. These are rational approximations to f. The Cayley coordinates and polynomial representation are exact. The logarithm extends smoothly at identity with derivative (A-A^T)/2. The angle itself has a cusp along signed rotation paths and d theta/d tr = -1/(2 sin theta) diverges. The axis has no unique limit there. The removable failure belongs to the composite formula. This local chart does not cover half turns.

## C. What changes in the twelve-point orbit

The `N0` construction is the orbit and the coupling of ranks 3, 4 and 6 in [Harris, Kamien and Lubensky, equations 14 to 16, version 2](https://arxiv.org/pdf/cond-mat/9901174#page=6). Take all cyclic shifts of (a,b,c) and all sign patterns with positive product. Write U = a^4+b^4+c^4, P = a^2 b^2+b^2 c^2+c^2 a^2 and V = (a^2-b^2)(b^2-c^2)(c^2-a^2).

For t = (x,y,z) put F_j(t) = sum_p (p dot t)^j on the orbit. Averaging signs and cycling gives F_3 = 72abc xyz and F_4 = 4(U-3P)(x^4+y^4+z^4) + 12P |t|^4. This derivation is independent of fitting the two examples. Also F_2 is radial, explaining the failure of S9. Since A_j = grad F_(j+1)/(j+1), the radial gradient drops out of the bracket. The remaining determinant is 96abc(U-3P) times

    [(yz,zx,xy), (x^3,y^3,z^3), (x,y,z)] = -(x^2-y^2)(y^2-z^2)(z^2-x^2).

This polynomial is harmonic. Its Laplacian would be alternating in the squared variables of degree two in those variables, which is impossible because every such alternant is divisible by their degree three Vandermonde. Thus only the trace-free rank six part contributes to its sum over the orbit. F_3 is harmonic and the trace correction for F_4 is radial. For general harmonic inputs of ranks three and four, project the degree six bracket onto its harmonic part. The projection commutes with rotations and leaves the displayed orbit polynomial unchanged. The resulting bilinear map is nonzero on the orbit at (1,2,3). It is unique up to scale since spin six occurs once in the tensor product of spins three and four. Pairing with the rank six moment thus gives equation 15 up to a constant. Summing twelve identical terms yields **S13 = abc V (U - 3P)** in our normalization. As another check, the Laplacians of U and P in the parameters are 12 and 4 times a^2+b^2+c^2, respectively.

The exact quartic pseudoscalar invariant **S13 = abc V (U - 3P)** is verified algebraically across all 7 orbits in this bundle. Harris, Kamien and Lubensky derive the same orbit coupling of ranks 3, 4 and 6; the present work confirms the U - 3P coefficient directly by exact rational computation on every orbit. For comparison, the alternative form U - 4P gives -98 at (1,2,3) and -63 at (1,2,4), against the measured -49 and +21. The `N1_prov` comparison gives -49 versus -98 at (1,2,3) and **+21 versus -63 at (1,2,4)**. The two required rescalings are 1/2 and -1/3. The cross determinant is 5145/1. Both quartics are even. It is the common abc V prefactor that makes the complete observable odd. The opposite signs refer to a fixed common prefactor and sign convention. They are not an absolute chemical assignment.

## Limits of the evidence

The exact identities explain the parity and degree obstructions. The measurements in STUDY_REPORT.md cover only the listed synthetic shapes and five floating-point angles. The largest tested matrix error was 1.00971e-15. Neither numerical robustness for arbitrary inputs nor biological classification accuracy follows from this finite experiment.
