#!/usr/bin/env python3
"""
The open cells of 2 alpha in mixed and in equal characteristic are isomorphic by an explicit map of digits,
and the rings agree only to second order (27 December 2026).

Builds on: section_13_1_library_witt_vectors_with_i_over_any_finite_field_of_characteristic_two (this folder).
O_q = W(F_q)[i], pi = 1 + i; an element of O_q/pi^4 has digits (x0, x1, x2, x3), x = sum [x_j] pi^j.

Pinned, all exact:
- 2 = pi^2 + pi^3 modulo pi^4 and -1 = 1 + pi^2 + pi^3 modulo pi^4.
- The digit map O_q/pi^n -> F_q[t]/t^n is a ring isomorphism for n = 1, 2 (every pair of elements, q = 2, 4, 8).
  For n = 3 it is multiplicative and not additive; for n = 4 it is neither (counted over every pair, q = 2, 4).
  (Corrected: an earlier form of this docstring said "neither additive nor multiplicative for n = 3,
  4"; at n = 3 the digit map is multiplicative, because the
  carry of [u] + [v] lies in pi^2 and is multiplied by pi at least once.)
- The inverse of a unit x = (a, b, e, f) of O_q/pi^4 has the digits
  (1/a, b/a^2, e/a^2 + b^2/a^3, (b + f)/a^2 + b^3/a^4); every unit, q = 2, 4, 8, 16.
- Gluing. Phi_0(x0, x1, x2, x3) = x0 + x1 t + x2 t^2 + (x3 + x1) t^3 on the chart (1 : x) and Phi_1 = the plain
  digit map on the chart (y : 1) satisfy Phi_1(1/x) = 1/Phi_0(x) in F_q[t]/t^4 for every unit x, q = 2, 4, 8, 16.
  The plain digit map on both charts fails exactly at the units with x1 != 0, by (x1/x0^2) t^3. The mirror
  pair (plain on the chart (1 : x), corrected on the chart (y : 1)) glues as well.
- Translations of the fibres. Phi_0(x + pi^2 ([h0] + [h1] pi)) = Phi_0(x) + t^2 (h0 + h1 t); every x and h,
  q = 2, 4, 8. The element 1 + pi^2 X of the congruence subgroup moves (1 : x) to (1 : x + pi^2 h) with
  h = X21 + (X22 - X11) x - X12 x^2 modulo pi^2 (every X with Teichmueller entries and every x, q = 2, 4).
- The walk and the residue family. For z a primitive seventh root of unity in F_8 and c = z/(1 + z):
  Phi_0 of the walk's point minus the residue family's point 1 + t + t^2 equals t^2 (c + (c + c^2) t);
  c + c^2 = 1/(z + 1/z); the class of (c, c + c^2) modulo F_2 x F_2 determines and is determined by {z, 1/z}.

READING, open (may or may not be physics in terms of our current understanding): none is made here.
"""
import sys, itertools
from section_13_1_library_witt_vectors_with_i_over_any_finite_field_of_characteristic_two import Ring

ok = True
def check(c, label):
    global ok
    ok = ok and bool(c)
    print(("   [pass] " if c else "   [FAIL] ") + label); sys.stdout.flush()

R2 = Ring(1)
print("== 1. The rings O_q/pi^n and F_q[t]/t^n ==")
check(R2.digits(R2.two, 4) == (0, 0, 1, 1), "2 = pi^2 + pi^3 modulo pi^4")
check(R2.digits(R2.sub(R2.zero, R2.one), 4) == (1, 0, 1, 1), "-1 = 1 + pi^2 + pi^3 modulo pi^4")
check(R2.digits(R2.i, 4) == (1, 1, 1, 1), "i = 1 + pi + pi^2 + pi^3 modulo pi^4")
for d in (1, 2, 3):
    R = Ring(d)
    for n in (1, 2, 3, 4):
        if R.q ** (2 * n) > 70000: continue
        els = [(ds, R.from_digits(ds)) for ds in itertools.product(range(R.q), repeat=n)]
        bad_add = bad_mul = 0
        for (dx, x) in els:
            for (dy, y) in els:
                if R.digits(R.add(x, y), n) != R.tadd(dx, dy): bad_add += 1
                if R.digits(R.mul(x, y), n) != R.tmul(dx, dy): bad_mul += 1
        tot = len(els) ** 2
        if n <= 2:
            check(bad_add == 0 and bad_mul == 0, "q = %d, n = %d: the digit map is a ring isomorphism (%d pairs)" % (R.q, n, tot))
        elif n == 3:
            check(bad_add > 0 and bad_mul == 0, "q = %d, n = 3: multiplicative on all %d pairs, not additive on %d of them" % (R.q, tot, bad_add))
        else:
            check(bad_add > 0 and bad_mul > 0, "q = %d, n = 4: not additive on %d and not multiplicative on %d of %d pairs" % (R.q, bad_add, bad_mul, tot))

print("== 2. Inverse digits and the gluing of the two charts ==")
ONE4 = (1, 0, 0, 0)
for d in (1, 2, 3, 4):
    R = Ring(d); f = R.fmul
    n_units = inv_ok = glue_ok = mirror_ok = plain_fail = plain_fail_pred = mism_ok = 0
    for a, b, e, ff in itertools.product(range(R.q), repeat=4):
        if a == 0: continue
        n_units += 1
        ia = R.finv(a); ia2 = f(ia, ia); ia3 = f(ia2, ia); ia4 = f(ia2, ia2)
        Y = (ia, f(b, ia2), f(e, ia2) ^ f(f(b, b), ia3), f(b ^ ff, ia2) ^ f(f(f(b, b), b), ia4))
        inv_ok += R.digits(R.mul(R.from_digits((a, b, e, ff)), R.from_digits(Y)), 4) == ONE4
        glue_ok += R.tmul((a, b, e, ff ^ b), Y) == ONE4                       # Phi_0(x) * Phi_1(1/x) = 1
        mirror_ok += R.tmul((a, b, e, ff), (Y[0], Y[1], Y[2], Y[3] ^ Y[1])) == ONE4
        pl = R.tmul((a, b, e, ff), Y)
        plain_fail += pl != ONE4; plain_fail_pred += b != 0
        tv = R.tinv((a, b, e, ff))
        mism_ok += R.tadd(tv, Y) == (0, 0, 0, f(b, ia2))
    check(inv_ok == n_units, "q = %d: the inverse digit formula holds at all %d units of O_q/pi^4" % (R.q, n_units))
    check(glue_ok == n_units, "q = %d: Phi_1(1/x) = 1/Phi_0(x) at all %d units" % (R.q, n_units))
    check(mirror_ok == n_units, "q = %d: the mirror pair glues at all %d units" % (R.q, n_units))
    check(plain_fail == plain_fail_pred and mism_ok == n_units,
          "q = %d: the plain digit map fails to glue at the %d units with x1 != 0, by (x1/x0^2) t^3 exactly" % (R.q, plain_fail))

print("== 3. Translations of the fibres and the congruence subgroup ==")
for d in (1, 2, 3):
    R = Ring(d); good = tot = 0
    pi2 = R.mul(R.pi, R.pi)
    shifts = {(h0, h1): R.mul(pi2, R.from_digits((h0, h1))) for h0 in range(R.q) for h1 in range(R.q)}
    for dx in itertools.product(range(R.q), repeat=4):
        x = R.from_digits(dx)
        for (h0, h1), s in shifts.items():
            tot += 1
            dz = R.digits(R.add(x, s), 4)
            good += (dz[0], dz[1], dz[2], dz[3] ^ dz[1]) == (dx[0], dx[1], dx[2] ^ h0, dx[3] ^ dx[1] ^ h1)
    check(good == tot, "q = %d: Phi_0(x + pi^2 h) = Phi_0(x) + t^2 h for all %d pairs (x, h)" % (R.q, tot))
for d in (1, 2):
    R = Ring(d); good = tot = 0
    pi2 = R.mul(R.pi, R.pi)
    for X in itertools.product(range(R.q), repeat=4):                          # X = [[X11, X12], [X21, X22]], Teichmueller entries
        X11, X12, X21, X22 = (R.T[v] for v in X)
        for dx in itertools.product(range(R.q), repeat=4):
            x = R.from_digits(dx); tot += 1
            top = R.add(R.one, R.mul(pi2, R.add(X11, R.mul(X12, x))))
            bot = R.add(x, R.mul(pi2, R.add(X21, R.mul(X22, x))))
            xn = R.mul(bot, R.inv(top))
            h = R.sub(R.add(X21, R.mul(R.sub(X22, X11), x)), R.mul(X12, R.mul(x, x)))
            good += R.digits(xn, 4) == R.digits(R.add(x, R.mul(pi2, h)), 4)
    check(good == tot, "q = %d: (1 + pi^2 X)(1 : x) = (1 : x + pi^2 (X21 + (X22 - X11) x - X12 x^2)) for all %d pairs (X, x)" % (R.q, tot))

print("== 4. The walk's point against the residue family's point, over F_8 ==")
R = Ring(3); f = R.fmul
inv_classes = {}
for zb in range(2, 8):
    z = R.T[zb]; zi = R.mul(z, R.i)
    x = R.mul(R.mul(R.i, R.sub(R.one, zi)), R.inv(R.add(R.one, zi)))
    dx = R.digits(x, 4); c = f(zb, R.finv(zb ^ 1))
    phi = (dx[0], dx[1], dx[2], dx[3] ^ dx[1])
    diff = R.tadd(phi, (1, 1, 1, 0))
    good = dx == (1, 1, 1 ^ c, 1 ^ c ^ f(c, c)) and diff == (0, 0, c, c ^ f(c, c)) and f(c ^ f(c, c), zb ^ R.finv(zb)) == 1
    inv_classes.setdefault((c & ~1, (c ^ f(c, c)) & ~1), set()).add(zb)
    check(good, "z = %d: digits (1, 1, 1 + c, 1 + c + c^2), Phi_0(P) - P' = t^2 (c + (c + c^2) t), c + c^2 = 1/(z + 1/z); c = %d" % (zb, c))
check(sorted(sorted(v) for v in inv_classes.values()) == sorted(sorted({z, R.finv(z)}) for z in range(2, 8) if z <= R.finv(z)),
      "the class of (c, c + c^2) modulo F_2 x F_2 separates the three pairs {z, 1/z} and nothing more")
check(all(((c & ~1) != 0) for (c, _) in inv_classes), "the class of c modulo F_2 is non-zero for every walk")
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
