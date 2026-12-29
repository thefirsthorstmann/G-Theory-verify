#!/usr/bin/env python3
"""
The two points compared by Proposition 13.1.15, to fourth order, for every letter, momentum and place (27 December 2026).

Builds on: section_13_1_library_witt_vectors_with_i_over_the_field_of_eight_elements (this folder). Independent of the version 8 archive program
section_13_1_propositions_13_1_11_to_13_1_17_the_routes_of_the_closing_paragraph.py, Section 5, whose four
digits it reproduces by another route (zeta_7 is sent to a Teichmueller representative in Z[x]/(x^3+x+1, 2^K)).

Pinned, all exact:
- For the letters b = 3, 5, the momenta m = 1..13 with 7 not dividing m, and the places P+ (zeta -> [w],
  w^3 + w + 1 = 0) and P- (zeta -> [w^3]): pi^2 Z = -N E(m) N sigma_b(E(m)), N = [[1, 1], [i, -i]], is
  integral, non-zero modulo pi, of determinant pi^4; so Z = Y sigma_b(Y) has relative position exactly
  2 alpha, and its lattice is pi^-2 (O (1, x) + pi^4 O^2) with x = i (1 - z i)/(1 + z i), z = zeta^m.
- x does not depend on the letter, and depends on m only modulo 7.
- The Teichmueller digits of x modulo pi^4 are (1, 1, 1/(1 + zb), 1 + c + c^2), zb the residue of z in F_8
  and c = zb/(1 + zb). The third digit runs through the six elements of F_8 outside F_2.
- The Frobenius of O over Z_2[i] carries the point of momentum m to that of momentum 2m; each orbit has
  three points, so no point of a walk is rational over F_2 beyond second order.
- The first step Y has the point (1 : i) of P^1(O/pi^2), with digits (1, 1).
- The residue family at the diagonal: t^2 M_1(t)^2 = [[t + t^2, 1], [t, 1 + t + t^2]] modulo 2, of rank one
  modulo t^4 with the point (1 : 1 + t + t^2); M_1(t) has the point (1 : 1 + t) modulo t^2.

READING, open (may or may not be physics in terms of our current understanding): none is made here.
"""
import sys
from section_13_1_library_witt_vectors_with_i_over_the_field_of_eight_elements import *

ok = True
def check(c, label):
    global ok
    ok = ok and bool(c)
    print(("   [pass] " if c else "   [FAIL] ") + label); sys.stdout.flush()

def mat(a, b, c, d): return [[a, b], [c, d]]
def mmul(A, B): return [[A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]],
                        [A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]]]
def mdet(A): return A[0][0] * A[1][1] - A[0][1] * A[1][0]
N = mat(ONE, ONE, I, -I)
W = 2                                  # w, a root of x^3 + x + 1, as an element of F_8
PLACES = {"P+": 1, "P-": 3}            # zeta -> [w^j]

def zeta_pow(e, j): return TEICH[f8pow(W, (j * e) % 7)]
def E(m, j, b=1):
    """sigma_b(E_z(m)) at the embedding zeta -> [w^j]: eta = -zeta^4, eta^m = (-1)^m zeta^(4 m)."""
    sgn = ONE if m % 2 == 0 else -ONE
    return mat(sgn * zeta_pow(-4 * m * b, j), ZERO, ZERO, sgn * zeta_pow(4 * m * b, j))

print("== 1. The two-step Z = Y sigma_b(Y) at P+ and P-, all letters and momenta ==")
rows = {}
allint = True; allrank = True; alldet = True
for pname, j in PLACES.items():
    for b in (3, 5):
        for m in range(1, 14):
            if m % 7 == 0: continue
            A = mmul(mmul(mmul(N, E(m, j)), N), E(m, j, b))
            A = [[-e for e in r] for r in A]                       # pi^2 Z
            alldet = alldet and (mdet(A) == PI ** 4)
            col = 0 if A[0][0].is_unit() else 1
            allrank = allrank and A[0][col].is_unit()
            x = A[1][col] * A[0][col].inv()
            z = zeta_pow(m, j)
            xc = I * (ONE - z * I) * (ONE + z * I).inv()           # closed form
            d4 = digits(x, 4)
            rows[(pname, b, m)] = (z.res(), d4, digits(x, 6) == digits(xc, 6))
check(alldet, "det(pi^2 Z) = pi^4 in all 48 cases, so det Z = 1")
check(allrank, "pi^2 Z is integral with a unit in its first row in all 48 cases: relative position exactly 2 alpha")
check(all(v[2] for v in rows.values()), "x = i (1 - z i)/(1 + z i), z = zeta^m, to sixth order in all 48 cases")
check(all(rows[(p, 3, m)][1] == rows[(p, 5, m)][1] for p in PLACES for m in range(1, 14) if m % 7),
      "the point does not depend on the letter")
check(all(rows[(p, b, m)][1] == rows[(p, b, m + 7)][1] for p in PLACES for b in (3, 5) for m in range(1, 7)),
      "the point depends on the momentum only modulo 7")
pred = True
for (p, b, m), (zb, d4, _) in rows.items():
    c = f8mul(zb, f8inv(zb ^ 1))
    pred = pred and d4 == [1, 1, f8inv(zb ^ 1), 1 ^ c ^ f8mul(c, c)]
check(pred, "digits of x modulo pi^4 are (1, 1, 1/(1 + zb), 1 + c + c^2), c = zb/(1 + zb), in all 48 cases")
print("   place, m mod 7, residue zb of z, digits (x0, x1, x2, x3) of x; F_8 = F_2[w]/(w^3 + w + 1):")
for p in PLACES:
    for m in range(1, 7):
        zb, d4, _ = rows[(p, 3, m)]
        print("     %s  m = %d   zb = %-8s  x = (%s)" % (p, m, F8NAME[zb], ", ".join(F8NAME[d] for d in d4)))
third = sorted(set(v[1][2] for v in rows.values())); fourth = sorted(set(v[1][3] for v in rows.values()))
check(third == [2, 3, 4, 5, 6, 7], "the third digit runs through the six elements of F_8 outside F_2")
print("   fourth digits occurring:", [F8NAME[d] for d in fourth])
check(all(d not in (0,) for d in fourth), "the fourth digit is never 0")

print("== 2. The Frobenius of O over Z_2[i] and the momenta ==")
frob = True
for p in PLACES:
    for m in range(1, 7):
        d = rows[(p, 3, m)][1]; d2 = rows[(p, 3, (2 * m) % 7)][1]
        frob = frob and [f8mul(u, u) for u in d] == d2
check(frob, "squaring the digits carries the point of momentum m to the point of momentum 2m")
orbits = set()
for p in PLACES:
    for m in range(1, 7):
        orbits.add(frozenset(tuple(rows[(p, 3, (m * 2 ** k) % 7)][1]) for k in range(3)))
check(all(len(o) == 3 for o in orbits), "every Frobenius orbit of walk points has three elements: no walk point is F_2-rational")
check(len(set(tuple(v[1]) for v in rows.values())) == 6, "the 48 cases give six distinct points modulo pi^4")

print("== 3. The first step Y = F_0 E_z(m): its point of P^1(O/pi^2) ==")
first = True
for pname, j in PLACES.items():
    for m in range(1, 7):
        A = mmul(N, E(m, j)); A = [[I * e for e in r] for r in A]  # pi Y = i N E
        col = 0 if A[0][0].is_unit() else 1
        first = first and digits(A[1][col] * A[0][col].inv(), 2) == [1, 1]
check(first, "pi Y is integral with point (1 : x), x = 1 + pi modulo pi^2, the point (1 : i), in all cases")

print("== 4. The residue family at the diagonal, over F_2[t]/t^4 ==")
def pm(a, b, n=8):                       # polynomials over F_2 as bit masks, truncated at t^n
    r = 0
    for k in range(n):
        if (a >> k) & 1: r ^= b << k
    return r & ((1 << n) - 1)
# t M_1(t) = [[t, 1], [t, 1 + t]]
tM = [[0b10, 1], [0b10, 0b11]]
t2M2 = [[pm(tM[0][0], tM[0][0]) ^ pm(tM[0][1], tM[1][0]), pm(tM[0][0], tM[0][1]) ^ pm(tM[0][1], tM[1][1])],
        [pm(tM[1][0], tM[0][0]) ^ pm(tM[1][1], tM[1][0]), pm(tM[1][0], tM[0][1]) ^ pm(tM[1][1], tM[1][1])]]
check(t2M2 == [[0b110, 1], [0b10, 0b111]], "t^2 M_1(t)^2 = [[t + t^2, 1], [t, 1 + t + t^2]] modulo 2")
xr = t2M2[1][1]                           # second column (1, 1 + t + t^2)
check(pm(t2M2[0][0], xr, 4) & 0b1111 == t2M2[1][0], "first column = (t + t^2)(1, 1 + t + t^2) modulo t^4: rank one, point (1 : 1 + t + t^2)")
check(xr == 0b111, "digits of the residue family's point: (1, 1, 1, 0), all in F_2")
check((tM[1][1] & 0b11) == 0b11 and tM[0][1] == 1, "M_1(t) has the point (1 : 1 + t) modulo t^2")
print("== summary ==")
print("   walk:    x = 1 + pi + [1/(1+zb)] pi^2 + [1 + c + c^2] pi^3  (mod pi^4),  c = zb/(1+zb)")
print("   residue: x = 1 + t + t^2 (mod t^4)")
print("   they agree in the first two digits and differ in the third in all cases; in the fourth in all cases.")
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
