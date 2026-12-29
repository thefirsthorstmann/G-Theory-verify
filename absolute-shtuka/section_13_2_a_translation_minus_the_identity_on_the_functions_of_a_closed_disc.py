"""Checks for Lemma 13.2.48a (28 December 2026 UTC): a translation minus the identity
is not surjective on the functions of a closed disc that it preserves.

Pinned, all exact (fractions; polynomials as coefficient lists):
- (a) for every monomial v^m, m <= 24, and the symbolic shift e: (v - e)^m - v^m equals
      sum_{k>=1} ((-e)^k / k!) d^k v^m, and equals d(M v^m) with
      M = sum_{k>=1} ((-e)^k / k) d^(k-1)/(k-1)!  (coefficients compared as polynomials in e);
- (b) the matrix entries of d^k/k! on monomials are the binomial coefficients (integers);
- (c) 2-adic: v_2(k) <= log_2(k), so |1/k| <= k, for k <= 4096;
- (d) forward difference: Delta (u)_(k+1) = (k+1) (u)_k for k <= 24, and
      (tau - 1) = -Delta o tau on (u)_k, where (tau h)(u) = h(u - 1);
- (e) the two witnesses: for a_m = 2^k at m = 2^(2k) - 1 the quotient a_m/(m+1) has
      2-adic valuation -k (k = 1..12), so its absolute value 2^k is unbounded.
"""
from fractions import Fraction as Fr
from math import comb, factorial

ok = True
def report(name, cond):
    global ok
    ok = ok and bool(cond)
    print(("PASS " if cond else "FAIL ") + name)

# polynomials in two variables (v, e) as dict {(i, j): coeff} meaning v^i e^j
def add(p, q, s=1):
    r = dict(p)
    for k, c in q.items():
        r[k] = r.get(k, 0) + s * c
        if r[k] == 0:
            del r[k]
    return r
def dv(p):
    return {(i - 1, j): c * i for (i, j), c in p.items() if i > 0}
def scale(p, c, epow=0):
    return {(i, j + epow): c * x for (i, j), x in p.items()}

for m in range(0, 25):
    mono = {(m, 0): Fr(1)}
    shifted = {(m - k, k): Fr(comb(m, k) * (-1) ** k) for k in range(0, m + 1)}
    lhs = add(shifted, mono, -1)
    # (a1) Taylor form
    rhs, d = {}, dict(mono)
    for k in range(1, m + 1):
        d = dv(d)
        rhs = add(rhs, scale(d, Fr((-1) ** k, factorial(k)), k))
    a1 = (lhs == rhs)
    # (a2) d o M
    Mv, d = {}, dict(mono)
    for k in range(1, m + 2):
        # d currently holds d^(k-1) v^m
        Mv = add(Mv, scale(d, Fr((-1) ** k, k * factorial(k - 1)), k))
        d = dv(d)
    a2 = (dv(Mv) == lhs)
    if not (a1 and a2):
        report("(a) identities at m = %d" % m, False)
report("(a) (v-e)^m - v^m = sum (-e)^k d^k/k! v^m = d(M v^m), m = 0..24", ok)

b = all(Fr(factorial(m), factorial(m - k) * factorial(k)) == comb(m, k)
        for m in range(0, 40) for k in range(0, m + 1))
report("(b) entries of d^k/k! on monomials are binomial coefficients", b)

def v2(n):
    c = 0
    while n % 2 == 0:
        n //= 2; c += 1
    return c
report("(c) 2^(v_2(k)) <= k for k = 1..4096", all(2 ** v2(k) <= k for k in range(1, 4097)))

# one-variable polynomials in u as lists of Fractions
def padd(p, q, s=1):
    n = max(len(p), len(q)); r = [Fr(0)] * n
    for i, c in enumerate(p): r[i] += c
    for i, c in enumerate(q): r[i] += s * c
    while r and r[-1] == 0: r.pop()
    return r
def pmul(p, q):
    r = [Fr(0)] * (len(p) + len(q) - 1) if p and q else []
    for i, a in enumerate(p):
        for j, c in enumerate(q): r[i + j] += a * c
    return r
def compose_shift(p, s):          # p(u + s)
    r, power = [], [Fr(1)]
    for c in p:
        r = padd(r, [c * x for x in power]); power = pmul(power, [Fr(s), Fr(1)])
    return r
def falling(k):
    r = [Fr(1)]
    for i in range(k): r = pmul(r, [Fr(-i), Fr(1)])
    return r
d_ok, t_ok = True, True
for k in range(0, 25):
    f1 = falling(k + 1)
    delta = padd(compose_shift(f1, 1), f1, -1)
    d_ok = d_ok and (delta == [(k + 1) * c for c in falling(k)])
    h = falling(k)
    tau_h = compose_shift(h, -1)
    lhs = padd(tau_h, h, -1)                                   # (tau - 1) h
    rhs = [-c for c in padd(compose_shift(tau_h, 1), tau_h, -1)]  # -Delta(tau h)
    while rhs and rhs[-1] == 0: rhs.pop()
    t_ok = t_ok and (lhs == rhs)
report("(d) Delta (u)_(k+1) = (k+1)(u)_k, k = 0..24", d_ok)
report("(d) tau - 1 = -Delta o tau on (u)_k, k = 0..24", t_ok)

e_ok = True
for k in range(1, 13):
    m = 2 ** (2 * k) - 1
    q = Fr(2 ** k, m + 1)
    e_ok = e_ok and (q == Fr(1, 2 ** k))
report("(e) a_m/(m+1) = 2^(-k) at m = 2^(2k) - 1, k = 1..12 (absolute value 2^k)", e_ok)
print("ALL PASS" if ok else "SOME FAIL")
