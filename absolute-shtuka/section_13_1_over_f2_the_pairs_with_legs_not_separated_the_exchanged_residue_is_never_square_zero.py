"""28 December 2026. Over F2, for every (e, m) with m in {1, s, s+1, s(s+1)} and deg e <= 9,
the matrix b* of Lemma 13.1.55d(c) is computed from its formulas (polynomials over F2 as Python integers,
bit i = coefficient of s^i), and for each (e, m) with b* polynomial and e, m not both constant it is
checked that Y* = [[p, y], [q, p]] is not square-zero, that is p^2 + y q != 0.

Why: with the legs exchanged, the restriction of the first twist to the line s2 = 0 has X0 conjugate by a
constant matrix to Y*(s1). A proof by hand shows that p^2 + y q has order exactly one at s = 0 (when s
divides m) or at s = 1 (when s + 1 divides m), and that p != 0 when m = 1. With Corollary 13.1.55w(a) this
gives: over F2, when A2 restricts to I on the line s2 = 0 and X0 is square-zero, the legs are separated.
Also counted: the (e, m) for which b* is polynomial, against Proposition 13.1.55p(b).
"""
def mul(a, b):
    r = 0
    while a:
        if a & 1:
            r ^= b
        a >>= 1; b <<= 1
    return r

def divmod2(a, b):
    q = 0; db = b.bit_length()
    while a and a.bit_length() >= db:
        sh = a.bit_length() - db
        q ^= 1 << sh; a ^= b << sh
    return q, a

def sq(a):
    return mul(a, a)

def subst_sq(a):  # a(s^2) = a(s)^2 over F2
    return sq(a)

S = 0b10
MS = {"1": 1, "s": 0b10, "s+1": 0b11, "s(s+1)": 0b110}
count_poly = {k: 0 for k in MS}; count_pred = {k: 0 for k in MS}; bad = 0
for name, m in MS.items():
    for e in range(1 << 10):
        if m == 1 and e < 2:
            continue                       # e and m both constant
        et, mt = subst_sq(e), subst_sq(m)
        p = e ^ et; q = mt ^ m; E = S ^ et; P = S ^ e
        y, r = divmod2(mul(mt, sq(P)) ^ mul(m, sq(E)), mul(m, mt))
        if r:
            continue
        c1 = mul(y, mt) ^ mul(p, E); c2 = mul(q, E) ^ mul(p, mt)
        _, r1 = divmod2(mul(c1, E), mt); _, r2 = divmod2(mul(c2, E), mt)
        if r1 or r2:
            continue
        count_poly[name] += 1
        if sq(p) ^ mul(y, q) == 0:
            bad += 1
            print("SQUARE-ZERO Y*:", name, bin(e))
    for e in range(1 << 10):
        if m == 1 and e < 2:
            continue
        e0, e1 = e & 1, bin(e).count("1") & 1
        ok = (name in ("s", "s(s+1)") and e0 == 0 or name in ("1", "s+1")) and \
             (name in ("s+1", "s(s+1)") and e1 == 1 or name in ("1", "s"))
        count_pred[name] += ok
print("b* polynomial, by the formulas of Lemma 13.1.55d(c):", count_poly)
print("predicted by Proposition 13.1.55p(b):               ", count_pred)
print("pairs with Y* square-zero:", bad)
