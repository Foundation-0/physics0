# Why the 3 × 3 state is entangled

Use [Horodecki’s state from Section IV A](https://arxiv.org/pdf/quant-ph/9703004)
at parameter 3/5. Then the square root in the off-diagonal term is 4/5.
In lexicographic order from |00⟩ to |22⟩, the diagonal of 29ρ is
(3, 3, 3, 3, 3, 3, 4, 3, 4). Its nonzero entries above the diagonal are 3
at (0,4), (0,8) and (4,8), and 2 at (6,8), with indices starting at zero.
The two exact factorizations establish positivity of ρ and its partial
transpose on the second factor.

For a separable state, take any product vector x ⊗ y with positive weight
in a pure product decomposition. It must lie in the range of ρ. Indeed,
the expectation in any null vector is a sum of nonnegative squared overlaps
and each overlap must vanish. Transposing the second factor gives the same
argument for x ⊗ conjugate(y) in the range of the partial transpose. This is
the necessary part of the range criterion used here.

## Kernel equations

Write x = (a,b,c) and y = (d,e,f) with arbitrary complex coordinates.
Uppercase letters denote their complex conjugates. The verifier multiplies
each candidate null vector by its matrix and checks all nine components
of the result. Orthogonality to the two null vectors of ρ requires

```
h1 = ad − be           = 0
h2 = 2ad + cd − 2cf    = 0
```

The three null vectors of the partial transpose impose

```
g1 = aE − bD           = 0
g2 = bF − cE           = 0
g3 = 2aF − 2cD + cF    = 0
```

The verifier expands two further equations as polynomials with integer
coefficients. Both follow without dividing by a coordinate.

```
p = E g3 − 2F g1 − 2D g2  = cEF                  = 0
q = c conjugate(h2) + 2C g3 = 2cAD + 4CaF − 3CcD = 0
```

## Exhausting the possible supports

Each vector has seven possible nonempty sets of nonzero coordinates.
For each of the 49 pairs the verifier finds an equation with exactly one
nonzero term. Such a sum cannot vanish, irrespective of phases or magnitudes.
The table counts each pair at its first contradiction.

| Equation | h1 | h2 | g1 | g2 | g3 | p | q |
|---|---:|---:|---:|---:|---:|---:|---:|
| Pairs excluded | 24 | 11 | 6 | 5 | 1 | 1 | 1 |

For example, the last pair has only c, d, f nonzero. The equation q then
requires −3CcD = 0, an impossibility. No product vector can satisfy both
range conditions. Hence this state is entangled despite having positive
partial transpose.
