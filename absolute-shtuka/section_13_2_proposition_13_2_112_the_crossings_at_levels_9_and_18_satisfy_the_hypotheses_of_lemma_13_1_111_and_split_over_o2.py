#!/usr/bin/env python3
"""27 December 2026.  Independent finite check behind Proposition 13.2.121.

For every third turn F (16) and unit momentum m (12 values: m mod 18 prime to 3 at level 9; m a unit mod 36 at
level 18), and each letter (level 9: 2 and 5; level 18: 11 and 5), form the crossing Y = F.E_z(m) over Q(zeta_36)
and Y0 = Y (letter 2 or 11) or Y0 = sigma2(Y)^-1 (letter 5), tau = sigma2 : zeta36 -> zeta36^29 (fixes i = z^9,
sends zeta18 = z^2 to zeta18^11).  Exact arithmetic in Z[z]/(z^12 - z^6 + 1) with Fraction coefficients; the
power basis is a Z_2-basis of O2 = Z[zeta36] (x) Z_2 = W(F64)[i], so 2-adic integrality is coefficientwise.
omega = the 2-adic square root of -255 with omega = -1 mod 128, taken modulo 2^40 (only divisibility by 4 or 16
is read, so the truncation is harmless).

Pinned, all exact:
 - (H1) det Y0 = 1; (H2) pi Y0 has integral coordinates; (H3) 8 tr V0 = 1, so t = 1 for every crossing, both
   letters, both levels;
 - e+ Y0/pi and pi e- Y0 are integral at 2, each with an entry that is a unit at 2 (Lemma 13.1.111(iii));
 - M0 = e+ Y0/pi + pi e- Y0 has determinant a 2-adic unit (Proposition 13.2.121(i));
 - for the other root (-omega) the matrix in place of e+ Y0/pi is not integral (Proposition 13.2.132(iii)).
"""
import sys
from fractions import Fraction as Fr
D = 12
def mul(a, b):
    r = [Fr(0)] * 24
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y: r[i + j] += x * y
    for k in range(23, 11, -1):          # z^12 = z^6 - 1
        c = r[k]
        if c: r[k] = 0; r[k - 6] += c; r[k - 12] -= c
    return r[:12]
def add(a, b): return [x + y for x, y in zip(a, b)]
def sc(c, a): return [Fr(c) * x for x in a]
def mono(e):
    r = [Fr(0)] * 24; r[e % 36 if e % 36 < 24 else 0] = 0
    v = [Fr(0)] * 12; p = [Fr(0)] * 12; p[0] = Fr(1); zz = [Fr(0)] * 12; zz[1] = Fr(1)
    for _ in range(e % 36): p = mul(p, zz)
    return p
ONE = mono(0); ZERO = [Fr(0)] * 12; I = mono(9); PI = add(ONE, I); PIBAR = add(ONE, sc(-1, I))
def sig(a):                               # z -> z^29
    r = ZERO
    for k, x in enumerate(a):
        if x: r = add(r, sc(x, mono(29 * k)))
    return r
def mm(A, B): return [[add(mul(A[i][0], B[0][j]), mul(A[i][1], B[1][j])) for j in range(2)] for i in range(2)]
def ms(A, f): return [[f(A[i][j]) for j in range(2)] for i in range(2)]
def det(A): return add(mul(A[0][0], A[1][1]), sc(-1, mul(A[0][1], A[1][0])))
def adj(A): return [[A[1][1], sc(-1, A[0][1])], [sc(-1, A[1][0]), A[0][0]]]
def integral(x): return all(c.denominator == 1 for c in x)
def divby(x, n): return integral(sc(Fr(1, n), x))
def unit2(x):                             # x integral and not divisible by pi: x(1 - i)/2 not integral
    return integral(x) and not integral(sc(Fr(1, 2), mul(x, PIBAR)))
def munit(A): return any(unit2(A[i][j]) for i in range(2) for j in range(2))
w = -1
for k in range(7, 41):                    # Hensel: w^2 = -255 mod 2^(k+1), w = -1 mod 128
    if (w * w + 255) % (2 ** (k + 1)): w += 2 ** (k - 1)
assert (w * w + 255) % 2 ** 40 == 0 and (w + 1) % 128 == 0
sx = [[ZERO, ONE], [ONE, ZERO]]; sy = [[ZERO, sc(-1, I)], [I, ZERO]]; sz = [[ONE, ZERO], [ZERO, sc(-1, ONE)]]
turns = []
for s1 in (1, -1):
    for s2 in (1, -1):
        for s3 in (1, -1):
            for s0 in (1, -1):
                turns.append([[sc(Fr(1, 2), add(sc(s0, ONE if i == j else ZERO), mul(I, add(add(sc(s1, sx[i][j]), sc(s2, sy[i][j])), sc(s3, sz[i][j]))))) for j in range(2)] for i in range(2)])
fails = 0; count = 0
def check(c, label):
    global fails
    if not c: fails += 1; print("FAIL", label)
for level, ez, ms_ in ((9, 2, [m for m in range(18) if m % 3]), (18, 1, [m for m in range(36) if m % 2 and m % 3])):
    for letter in ("sigma2", "sigma2^-1"):
        mats = set()
        for F in turns:
            for m in ms_:
                E = [[mono(-ez * m), ZERO], [ZERO, mono(ez * m)]]
                Y = mm(F, E)
                Y0 = Y if letter == "sigma2" else adj(ms(Y, sig))
                key = str(Y0); 
                if key in mats: continue
                mats.add(key); count += 1
                V = Y0; T = Y0
                for _ in range(5): T = ms(T, sig); V = mm(V, T)
                lab = f"level {level} letter {letter} m {m}"
                check(det(Y0) == ONE, lab + " H1")
                pY = ms(Y0, lambda x: mul(PI, x))
                check(all(integral(pY[i][j]) for i in range(2) for j in range(2)), lab + " H2")
                check(sc(8, add(V[0][0], V[1][1])) == ONE, lab + " H3 t = 1")
                V16 = ms(V, lambda x: sc(16, x))
                P = [[add(add(sc(w, ONE if i == j else ZERO), V16[i][j]), sc(-1, ONE if i == j else ZERO)) for j in range(2)] for i in range(2)]   # w + 16V - 1
                Mn = [[add(add(sc(w, ONE if i == j else ZERO), sc(-1, V16[i][j])), ONE if i == j else ZERO) for j in range(2)] for i in range(2)]  # w - 16V + 1
                Ap, Am = mm(P, pY), mm(Mn, pY)      # e+ Y0/pi = Ap/(4 i w), pi e- Y0 = Am/(2 w)
                check(all(divby(Ap[i][j], 4) for i in range(2) for j in range(2)) and munit(ms(Ap, lambda x: sc(Fr(1, 4), x))), lab + " e+Y0/pi integral, unit entry")
                check(all(divby(Am[i][j], 2) for i in range(2) for j in range(2)) and munit(ms(Am, lambda x: sc(Fr(1, 2), x))), lab + " pi e-Y0 integral, unit entry")
                M = [[add(Ap[i][j], mul(sc(2, I), Am[i][j])) for j in range(2)] for i in range(2)]   # = 4 i w M0
                check(unit2(sc(Fr(1, 16), det(M))), lab + " det M0 a unit")
                check(not all(divby(Am[i][j], 4) for i in range(2) for j in range(2)), lab + " other root not integral")
        print(f"level {level}, letter {letter}: {len(mats)} distinct Y0 checked")
print(f"cases {count}; checks failed: {fails}")
sys.exit(1 if fails else 0)
