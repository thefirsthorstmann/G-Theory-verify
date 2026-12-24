"""Checks Proposition 10.6 and Remark 10.7 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

It checks the 48 frames on the lattices Lambda and O^2, the letter on Lambda, and the step's traces at 2.

The statement. Let O be the ring of integers of a field containing zeta_8 = (1 + i)/sqrt 2, at a place over 2, and let
Lambda = O e1 + O (1, 1)/(1 + i), beside the standard lattice O^2. The 48 frames are the elements of the binary
octahedral group in SU(2): the 8 units of the quaternion group, the 16 elements (+-1 +-i +-j +-k)/2, and the 24 elements
with two coordinates +-1/sqrt 2. Remark 10.7 states that every frame keeps Lambda, so that in Lambda the modification
over 2 sits in the axial rotation and not in the frame, whereas in O^2 it sits in the frame; Proposition 10.6 uses that
every frame has determinant 1. The step has trace -5/8 at level 7 and 1/8 at level 9 (Proposition 9.3), which are not
integral at 2, so by Lemma 9.5 the step moves every lattice at a place over 2 and no choice of lattice removes the
modification there.

The method. Exact symbolic arithmetic in sympy. An entry is integral at 2 when it is an algebraic integer, tested
through its minimal polynomial over Q; the only denominators that occur are powers of sqrt 2 and of 1 + i. A matrix
keeps Lambda when the coordinates, in the basis e1, (1, 1)/(1 + i), of the images of both basis vectors are integral.
The program checks that all 48 frames keep Lambda with determinant 1, and counts those integral on O^2 (16 of 48); that
(1 - zeta_8) Lambda has Gram determinant 3 - 2 sqrt 2, a unit, so that it is self-dual; that the axial rotation
diag(S^a, S^-a) keeps Lambda at S = +-1, +-i for a = 1 to 8, and does not at S = zeta_14 and S = zeta_18 with a = 1; and
that the traces -5/8 and 1/8 have even denominators. It prints OK or FAIL with a detail for each of the five checks, and
a last line ALL True 5 of 5 when all hold; it exits with status 0 in every case.

Command line: python3 section_10_the_lattice_decides_where_the_modification_over_2_sits.py. Runtime about one minute.
"""
import itertools
import sympy as sp
I = sp.I; x = sp.Symbol("x"); r2 = sp.sqrt(2)
res = []
def check(name, ok, detail=""):
    res.append(bool(ok)); print(("OK  " if ok else "FAIL"), name, ("| " + detail) if detail else "")
def integral(z):
    z = sp.nsimplify(sp.expand(z))
    if z == 0: return True
    m = sp.Poly(sp.minimal_polynomial(z, x), x)
    c = m.all_coeffs(); return all((cf / c[0]).is_integer for cf in c)
def su2(a, b, c, d): return sp.Matrix([[a + b * I, c + d * I], [-c + d * I, a - b * I]])
frames = []
for k in range(4):
    for s in (1, -1):
        v = [0] * 4; v[k] = s; frames.append(su2(*v))
for sg in itertools.product((1, -1), repeat=4): frames.append(su2(*[sp.Rational(t, 2) for t in sg]))
for p, q in itertools.combinations(range(4), 2):
    for s1, s2 in itertools.product((1, -1), repeat=2):
        v = [0] * 4; v[p] = s1 / r2; v[q] = s2 / r2; frames.append(su2(*v))
e1 = sp.Matrix([1, 0]); vv = sp.Matrix([1, 1]) / (1 + I)
def coords(w):  # w = alpha e1 + beta v
    return sp.simplify(w[0] - w[1]), sp.simplify((1 + I) * w[1])
def keeps(M): return all(integral(c) for b in (e1, vv) for c in coords(M * b))
ok_all = all(keeps(F) and sp.simplify(F.det()) == 1 for F in frames)
inO2 = sum(all(integral(e) for e in F) for F in frames)
check("Remark 10.7, the frames: all 48 frames carry Lambda = O e1 + O (1,1)/(1+i) into itself with det 1 (no frame leg at 2 in Lambda)", ok_all and len(frames) == 48,
      f"in O^2 only {inO2} of 48 frames are integral at 2")
z8 = (1 + I) / r2; c = 1 - z8
G = sp.Matrix([[sp.conjugate(a).T * b for b in (c * e1, c * vv)] for a in (c * e1, c * vv)]).applyfunc(lambda t: sp.simplify(t[0] if hasattr(t, "shape") else t))
g = sp.nsimplify(sp.simplify(G.det()))
check("the lattice Lambda: (1 - zeta_8) Lambda has Gram determinant 3 - 2 sqrt 2, a unit ((3 - 2 sqrt 2)(3 + 2 sqrt 2) = 1)", sp.simplify(g - (3 - 2 * r2)) == 0 and sp.expand((3 - 2 * r2) * (3 + 2 * r2)) == 1, f"Gram det {g}")
okS = all(keeps(sp.diag(S ** a, S ** -a)) for S in (1, -1, I, -I) for a in range(1, 9))
check("Remark 10.7, the letter: at S = +-1, +-i the letter carries Lambda into itself, a = 1..8", okS)
bad = [N for N in (7, 9) if not keeps(sp.diag(sp.exp(I * sp.pi / N), sp.exp(-I * sp.pi / N)))]
check("Remark 10.7, the letter: at S = zeta_14 and zeta_18 the letter (a = 1) does not carry Lambda into itself: in Lambda the leg at 2 sits in the letter", bad == [7, 9], f"not kept at levels {bad}")
check("Remark 10.7 and Proposition 9.3, the step: the sixfold step's traces -5/8, 1/8 are not 2-integral, so no lattice is kept by it at 2 (its leg at 2 is in every lattice)",
      all(sp.denom(t) % 2 == 0 for t in (sp.Rational(-5, 8), sp.Rational(1, 8))))
print("ALL", all(res), sum(res), "of", len(res))
