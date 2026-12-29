#!/usr/bin/env python3
"""27 December 2026. The mirror quotient j(T) = T + 1/T and the levels 7 and 9 over the prime 2.

Pinned, all exact:
- over Z: T^3 Psi_7(T + 1/T) = Phi_7(T), T^3 Psi_9(T + 1/T) = Phi_9(T), Phi_7(X) - Psi_7(X) Psi_9(X) =
  2 (3X^4 + 2X^3 - 3X^2 + 1), and T^6 Phi_7(T + 1/T) - Phi_7(T) Phi_9(T) has content exactly 2;
- over F_2: j^*(P+) = V(Phi_9), j^*(P-) = V(Phi_7); j = Frobenius on P-, j(z) = z^5 on P+; in F_64 the
  point zeta = w + 1/w of a ninth root w is a root of T^3 + T + 1, j^-1(zeta^3) = {zeta^2, zeta^5};
- the residue shtuka of Definition 13.1.8 has its entries in F_8(T); the partial fractions of Proposition 13.6.7;
- x^(q-1)((x + 1/x)^(q-1) + 1) = (x^(q-1) + 1)(x^(q+1) + 1)/(x + 1)^2 over F_2 for q = 2^f, f = 1..10;
- census, odd N1 from 3 to 255: the levels contained in j^*(level N1), in whole or in part.
Polynomials over F_2 are Python integers (bit k = coefficient of x^k)."""
import math
FAILS = 0; CHECKS = 0
def ok(c, msg=""):
    global FAILS, CHECKS
    CHECKS += 1
    if not c: FAILS += 1; print("FAIL", msg)
# ---- integer Laurent polynomials as dicts exponent -> coefficient
def lmul(a, b):
    r = {}
    for i, x in a.items():
        for j, y in b.items(): r[i + j] = r.get(i + j, 0) + x * y
    return {k: v for k, v in r.items() if v}
def ladd(a, b, s=1):
    r = dict(a)
    for k, v in b.items(): r[k] = r.get(k, 0) + s * v
    return {k: v for k, v in r.items() if v}
def lsub_eval(p, x):  # p (dict in X) evaluated at X = x (dict)
    r, pw = {}, {0: 1}
    for k in range(max(p) + 1):
        if k in p: r = ladd(r, {e: p[k] * v for e, v in pw.items()})
        pw = lmul(pw, x)
    return r
J = {1: 1, -1: 1}; sh = lambda p, k: {e + k: v for e, v in p.items()}
Phi7 = {k: 1 for k in range(7)}; Phi9 = {0: 1, 3: 1, 6: 1}
Psi7 = {3: 1, 2: 1, 1: -2, 0: -1}; Psi9 = {3: 1, 1: -3, 0: 1}
print("Section 1. Over the integers")
ok(sh(lsub_eval(Psi7, J), 3) == Phi7, "T^3 Psi7(j) = Phi7"); ok(sh(lsub_eval(Psi9, J), 3) == Phi9, "T^3 Psi9(j) = Phi9")
D = ladd(Phi7, lmul(Psi7, Psi9), -1); ok(D == {4: 6, 3: 4, 2: -6, 0: 2}, "Phi7 - Psi7 Psi9 = 2(3X^4+2X^3-3X^2+1)")
D2 = ladd(sh(lsub_eval(Phi7, J), 6), lmul(Phi7, Phi9), -1); g = 0
for v in D2.values(): g = math.gcd(g, v)
ok(g == 2, "content 2"); print("  content of T^6 Phi7(T+1/T) - Phi7 Phi9:", g, " number of nonzero coefficients:", len(D2))
# ---- F_2[x]
def pmul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return r
def pdivmod(a, b):
    q, db = 0, b.bit_length()
    while a.bit_length() >= db:
        s = a.bit_length() - db; q |= 1 << s; a ^= b << s
    return q, a
def pgcd(a, b):
    while b: a, b = b, pdivmod(a, b)[1]
    return a
def mobius(n):
    m, p, res = n, 2, 1
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0: return 0
            res = -res
        p += 1
    return -res if m > 1 else res
_c = {}
def phi2(n):  # Phi_n mod 2
    if n not in _c:
        num = den = 1
        for d in range(1, n + 1):
            if n % d == 0:
                mu = mobius(n // d)
                if mu == 1: num = pmul(num, (1 << d) | 1)
                if mu == -1: den = pmul(den, (1 << d) | 1)
        q, r = pdivmod(num, den); assert r == 0; _c[n] = q
    return _c[n]
def pull(p):  # T^deg p(T + 1/T) over F_2
    d = p.bit_length() - 1; r, pw = 0, 1
    for k in range(d + 1):
        if (p >> k) & 1: r ^= pw << (d - k)
        pw = pmul(pw, 0b101)
    return r
print("Section 2. Over F_2")
Pp, Pm = 0b1011, 0b1101
ok(phi2(7) == pmul(Pp, Pm), "Phi7 = P+ P-"); ok(pull(Pp) == phi2(9), "j^*(P+) = Phi9"); ok(pull(Pm) == phi2(7), "j^*(P-) = Phi7")
ok(pull(phi2(7)) == pmul(phi2(7), phi2(9)), "T^6 Phi7(T+1/T) = Phi7 Phi9 mod 2")
ok(pdivmod(0b101 ^ 0b1000, Pm)[1] == 0, "T^2 + 1 = T^3 on P-, so j = Frobenius there")
ok(pdivmod(0b101 ^ (1 << 6), Pp)[1] == 0, "T^2 + 1 = T^6 on P+, so j(z) = z^5 there")
MODW = 0b1001001  # F_64 = F_2[w]/(w^6 + w^3 + 1), w of order 9
def fm(a, b): return pdivmod(pmul(a, b), MODW)[1]
def fp(a, e):
    r = 1
    for _ in range(e % 63): r = fm(r, a)
    return r
w = 2; ok(fp(w, 9) == 1 and fp(w, 3) != 1, "w has order 9"); z = w ^ fp(w, 8)
ok(fp(z, 3) ^ z ^ 1 == 0 and fp(z, 8) == z, "zeta = w + 1/w is a root of T^3+T+1, in F_8")
ok(z ^ fp(z, 6) == fp(z, 5), "j(zeta) = zeta^5"); ok(fp(z, 2) ^ fp(z, 5) == fp(z, 3), "j(zeta^2) = j(zeta^5) = zeta^3")
print("Section 3. The residue shtuka has entries in F_8(T); partial fractions")
# (T - zeta)(T - zeta^3) M1(T - zeta^3) M1(T - zeta), M1(t) = [[1, 1/t], [1, 1 + 1/t]]; polynomials in T over F_64 as lists
def qmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] ^= fm(x, y)
    return r
def qadd(a, b):
    n = max(len(a), len(b)); a = a + [0] * (n - len(a)); b = b + [0] * (n - len(b)); return [x ^ y for x, y in zip(a, b)]
def tM1(cc): return [[[cc, 1], [1]], [[cc, 1], [cc ^ 1, 1]]]   # (T - c) M1(T - c), entries polynomials in T
A, Bm = tM1(fp(z, 3)), tM1(z)
P = [[qadd(qmul(A[i][0], Bm[0][j]), qmul(A[i][1], Bm[1][j])) for j in (0, 1)] for i in (0, 1)]
ok(all(fp(cf, 8) == cf for row in P for e in row for cf in e), "all coefficients in F_8")
ok(any(fp(cf, 2) != cf for row in P for e in row for cf in e), "not all in F_2")
a, b = fm(w, fp(z, 6)), fm(fp(w, 8), fp(z, 6))     # a = w/zeta, b = 1/(w zeta)
ok(a ^ b == 1 and fm(a, fp(w, 8)) ^ fm(b, w) == 0, "T = a (T - 1/w) + b (T - w)")
print("Section 4. The general identity for q = 2^f")
for f in range(1, 11):
    q = 1 << f; lhs = pull((1 << (q - 1)) | 1)        # x^(q-1) ((x + 1/x)^(q-1) + 1)
    num = pmul((1 << (q - 1)) | 1, (1 << (q + 1)) | 1); quo, rem = pdivmod(num, 0b101)
    ok(rem == 0 and lhs == quo, "identity f=%d" % f)
print("Section 5. Census: the levels in j^*(level N1), N1 odd, 3..255")
tot = lambda n: sum(1 for k in range(1, n + 1) if math.gcd(k, n) == 1)
both, whole = [], []
for N1 in range(3, 256, 2):
    ph = tot(N1); G = pull(phi2(N1)); ok(G.bit_length() - 1 == 2 * ph, "degree"); parts = []; rest = G
    for d in range(1, 6 * ph + 2, 2):
        pd = tot(d)
        if pd <= 2 * ph:
            g = pgcd(G, phi2(d)); dg = g.bit_length() - 1
            if dg > 0: parts.append((d, dg, pd)); rest = pdivmod(rest, g)[0]
    if rest == 1 and all(dg == pd for d, dg, pd in parts):
        whole.append((N1, [d for d, _, _ in parts]))
        if len(parts) == 2 and parts[0][0] != parts[1][0] and N1 in (parts[0][0], parts[1][0]): both.append((N1, [d for d, _, _ in parts]))
    if N1 in (3, 5, 7, 9, 15, 21, 31, 63, 127): print("   N1 = %3d: (level, degree inside, phi) %s%s" % (N1, parts, "" if rest == 1 else "  + points of levels beyond the window"))
print("  j^*(level N1) is a sum of whole levels for:", whole)
print("  j^*(level N1) = level N1 + one other level for:", both)
ok(both == [(7, [7, 9])], "only (7, 9)")
print("CHECKS:", CHECKS, " FAILS:", FAILS)
