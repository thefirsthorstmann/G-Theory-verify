"""28 December 2026. Over F2: for every m != 0 of degree at most 5 and every e of degree at
most 8, b* of Lemma 13.1.55d(c) is polynomial only for m in {1, s, s+1, s(s+1)} with the conditions of
Proposition 13.1.55p(b) (on which Theorem 13.1.55v rests). Polynomials over F2 as Python integers."""
import importlib.util, sys
def mul(a, b):
    r = 0
    while a:
        if a & 1: r ^= b
        a >>= 1; b <<= 1
    return r
def rem(a, b):
    db = b.bit_length()
    while a and a.bit_length() >= db:
        a ^= b << (a.bit_length() - db)
    return a
def quo(a, b):
    q = 0; db = b.bit_length()
    while a and a.bit_length() >= db:
        sh = a.bit_length() - db; q ^= 1 << sh; a ^= b << sh
    return q
S = 2; hits = {}; total = 0
for m in range(1, 1 << 6):
    for e in range(1 << 9):
        if m == 1 and e < 2: continue
        total += 1
        et, mt = mul(e, e), mul(m, m)
        p = e ^ et; q = mt ^ m; E = S ^ et; P = S ^ e
        num = mul(mt, mul(P, P)) ^ mul(m, mul(E, E))
        if rem(num, mul(m, mt)): continue
        y = quo(num, mul(m, mt))
        c1 = mul(y, mt) ^ mul(p, E); c2 = mul(q, E) ^ mul(p, mt)
        if rem(mul(c1, E), mt) or rem(mul(c2, E), mt): continue
        e0, e1 = e & 1, bin(e).count("1") & 1
        ok = (m in (1, 3) or e0 == 0) and (m in (1, 2) or e1 == 1) and m in (1, 2, 3, 6)
        hits.setdefault((m, ok), 0); hits[(m, ok)] += 1
print("pairs (m, e) tested:", total)
print("b* polynomial, by m (as bits) and whether 55p(b) predicts it:", sorted(hits.items()))
print("any m outside {1, s, s+1, s(s+1)} or any e outside the conditions:", any(not ok for (m, ok) in hits))
