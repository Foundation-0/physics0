# Study report on parity, averaging and identity stability

## Results against the specified gates

| Gate | Observation | Verdict |
|---|---|---|
| A, even inputs | 14/14 chiral pairs tied. Maximum velocity gap 0/1 exactly and 0.0 in binary64. Balanced accuracy 50.0%. | Pass |
| B, odd inputs | 14/14 mirror pairs separated (100.0%). All 6 controls gave zero. Matrix and scalar residuals 0/1. Stable identity had no exceptional values. | Pass |
| C, rescaling | Two anchor factors have determinant 5145/1. No common rational multiplier exists. | Pass |

The `N0` parity obstruction applies to the chosen even data. The `N1_prov` comparison measures exact distinguishability within mirror pairs. A reference member can be recognized by matching its signed value, with no fitted threshold. A common sign does not identify an L amino acid or a right-handed helix across shapes. In particular the three right-handed fragments do not all score with the same sign.

## Geometry and signed observations

The four-site example models N, C_alpha, C and C_beta in that order. Its two orientations stand for a synthetic L/D pair without stereochemical calibration. The irregular example discards labels. The origin and centroid cases witness the two degree thresholds. The helical examples approximate an alpha backbone with radius 2, rise 3/2 and positive turn having cosine -11/61 and sine 60/61, starting at (2,0,0). Inversion supplies the opposite hand. The ribbons, planar neighborhood and triangle have a reflecting plane. The reflection control interchanges a pair across z = 0 and fixes two other points. All controls have zero odd scores. The table gives original signs for long fractions, exact values otherwise. Zero designates controls checked on every unmarked channel.

| Sample | Sites | Channel | Original |
|---|---|---|---|
| labelled | 4 | weighted | -11070 |
| irregular | 4 | nine | -1025/32 |
| origin | 4 | nine | -13005/16 |
| centroid | 4 | nine | 6451200 |
| helix6 | 6 | nine | positive |
| ribbon6 | 6 | zero | 0 |
| helix8 | 8 | nine | negative |
| ribbon8 | 8 | zero | 0 |
| helix12 | 12 | nine | negative |
| ribbon12 | 12 | zero | 0 |
| plane | 4 | zero | 0 |
| reflection | 4 | zero | 0 |
| triangle | 3 | zero | 0 |
| 123 | 12 | thirteen | -35280 |
| 124 | 12 | thirteen | 90720 |
| 125 | 12 | thirteen | 3855600 |
| half | 12 | thirteen | -2205/512 |
| wide | 12 | thirteen | 48371634675/131072 |
| narrow | 12 | thirteen | positive |
| mixed | 12 | thirteen | 43230915/256 |

Every mirror is obtained by negating every recorded coordinate. The certificate gives the two complete score vectors. The paired examples count as benchmark cases, including a rescaled cluster. They are not independent draws from a population.

## Quartic comparison

The `N0` orbit mechanism and `N1_prov` opposite-sign test use the normalization derived in MANUSCRIPT.md. **At (1,2,4), +21 and -63 have opposite signs.** Multiplying by the common factor 4320 gives +90720 and -272160. There are 4 opposite signs among 7 comparisons.

| Parameters | Measured U - 3P | Alternative U - 4P | Opposite |
|---|---|---|---|
| 1, 2, 3 | -49 | -98 | no |
| 1, 2, 4 | 21 | -63 | yes |
| 1, 2, 5 | 255 | 126 | no |
| 1/2, 1, 3/2 | -49/16 | -49/8 | no |
| 1, 2, 17/4 | 15441/256 | -8703/256 | yes |
| 1, 2, 31/8 | 21441/4096 | -302463/4096 | yes |
| 3/2, 2, 9/2 | 391/16 | -889/8 | yes |

## Rotation and numerical checks

Seven quaternions include identity and six rotations about oblique axes. Their component denominators are 1, 5, 7, 9, 25, 49, 81. The reduced common rotation matrix denominators are 1, 25, 49, 81, 625, 2401, 6561. Both sides of all twenty cases give 280 comparisons of the complete scalar records. The first point of each original case supplies 3360 harmonic components across spins 1 through 4 and the seven rotations. Independent interpolation also checks the full matrices.

The `N1_prov` binary64 probe takes axis (1,2,2)/3 and s = theta/4. It uses t = s + s^3/3 + 2s^5/15 for the small-angle tangent and lifts to ((1-t^2),2t axis)/(1+t^2). The reference uses exact decimal angles in a rational Rodrigues expansion through sine degree 11 and cosine degree 12. Each omitted trigonometric remainder is below 1e-60 here by the alternating series bound. Errors are maximum absolute entry errors against this reference, including input conversion. Log errors compare the order two Pade rotation vector to the exact angle times axis. These local tests provide no uniform approximation claim on the full chart.

| Radians | Absolute angle error | Naive ratio | Naive angle slope vs trace | Max D error | Log error |
|---|---|---|---|---|---|
| 0 | 0 | NaN | -Inf | 0 | 0 |
| 1e-15 | 1e-15 | NaN | -Inf | 4.4444e-30 | 5.1804e-32 |
| 1e-12 | 1e-12 | NaN | -Inf | 4.4444e-24 | 8.0725e-29 |
| 1e-08 | 1e-08 | NaN | -Inf | 2.9444e-16 | 1.3948e-25 |
| 0.0001 | 4.1787e-12 | 1.0000000016666668 | -4999.9997993990855 | 1.0097e-15 | 3.1948e-21 |

The naive trace path rounded three nonzero angles to zero. Python scalar division by zero raises an exception, so the probe explicitly records the corresponding IEEE outcomes for the raw formulas. It counted 4 NaN ratios and 4 infinite slopes, including identity. These are analytic slope evaluations, without automatic differentiation. The rational path gave 0 NaN and 0 Inf. Its largest matrix error was 1.0097139e-15, below 1e-14. Its largest logarithm error was 3.1947824e-21.

## Reproduction

Run `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 PYCACHE=0 python3 -I -B run_r4.py --check --jobs 2`. For a clean build use `--write` with the four source files. The verifier binds both complete documents to computed templates. The other replay uses separately specified fixtures, ordered triple differences, harmonic interpolation and a logarithmic derivative count. The receipt lists mutation counts and mode agreement. Source pins and deterministic receipts protect against accidental drift under a trusted runner. They cannot authenticate a replacement of the runner and all external checksums together.
