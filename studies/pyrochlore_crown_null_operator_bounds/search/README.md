# Numerical search

These scripts found the weights. They use floating point and nothing in the proof depends on them. They need NumPy, SciPy and Clarabel, several GB of memory and about 25 minutes on four cores.

```sh
python3 orb4.py                      # crown geometry and operator orbits -> crown.pkl
python3 pre.py crown.pkl cr          # symmetry-reduced operators
python3 opt.py cr nn 15 nn.pkl
DL=.0006 python3 opt.py cr two 150 two.pkl
DL=.0005 python3 opt.py cr four 1500 four.pkl two.pkl
python3 mkcert.py cr four.pkl out.txt -538713500
```

`opt.py` is a bundle method: it collects low-lying eigenvectors of each block, solves a small semidefinite program inside a trust region and repeats. Its last digits depend on the machine. `mkcert.py` rounds the weights to integers over $10^9$ and restores the cover condition exactly. `geoms.py` builds the smaller trees used for comparison.
