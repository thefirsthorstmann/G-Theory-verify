"""Checks Proposition 9.17 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

All exact, with relative positions written modulo the centre:
- M1: one coroot, distance 2, is (2, 0) and lies in S_0(2, 2, 2) = {(2, 0), (1, 1)}, the strata of the Hilbert-Blumenthal
  model at e = 2.
- M2: twice the coroot, (4, 0), lies in no S_0(r, 2, 2), r = 0 to 20, so no one-legged standard model contains the walk
  at 7.
- M3: the (2, 0) cell has dimension 2, the (1, 1) cell is a point, and the convolution of two (2, 0) cells has dimension 4,
  the dimension of the (4, 0) cell.

Exit status 0 when every check holds. Runtime under one second.
"""
import sys
OUT = []
def claim(name, ok):
    OUT.append(bool(ok)); print(("HOLDS  " if ok else "FAILS  ") + name)
S0 = lambda r, e, d=2: [(s1, s2) for s1 in range(e + 1) for s2 in range(s1 + 1) if s1 + s2 == r]
dim = lambda mu: mu[0] - mu[1]                     # Schubert cell of (a, b) in the affine Grassmannian of GL_2
mod_centre = lambda mu: (mu[0] - mu[1], 0)
claim("M1  one coroot (distance 2) is (2,0) modulo the centre and lies in S_0(2,2,2) = [(1,1), (2,0)]",
      mod_centre((1, -1)) == (2, 0) and sorted(S0(2, 2)) == [(1, 1), (2, 0)] and (2, 0) in S0(2, 2))
claim("M2  twice the coroot (4,0) lies in no S_0(r, 2, 2) for r = 0..20, nor does any position of difference 4",
      all((4, 0) not in S0(r, 2) and all(s1 - s2 < 4 for s1, s2 in S0(r, 2)) for r in range(21)))
claim("M3  dim (2,0) = 2 = dim P1 x P1; dim (1,1) = 0; dim of the convolution (2,0) x~ (2,0) = 2 + 2 = 4 = dim (4,0)",
      dim((2, 0)) == 2 == 1 + 1 and dim((1, 1)) == 0 and dim((2, 0)) + dim((2, 0)) == dim((4, 0)) == 4)
print(f"\n{sum(OUT)} of {len(OUT)} claims hold"); sys.exit(0 if all(OUT) else 1)
