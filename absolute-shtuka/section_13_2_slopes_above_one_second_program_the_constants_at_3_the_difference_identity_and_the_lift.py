"""28 December 2026. Independent recomputations for slopes above one.

Exact arithmetic throughout (fractions, integer polynomials, Gaussian integers).
(a) p = 3: the binomial relation of Lemma 13.2.95a(ii) and the average of Lemma 13.2.95a(iii) over the cube roots
    of unity, in Q(w)[x], w^2 + w + 1 = 0; the kill statement for p = 5, 7 in Q[w]/Phi_p.
(b) the identity (g - 1) * sum b g^b = p modulo Phi_p(g) of Lemma 13.2.95b.
(c) the bound on n! and the Step 3 inequality of Proposition 13.2.95c.
(d) the level k0 and the constants for r = 3^-5 at p = 3, exponents of 3 kept as fractions.
(e) Lemma 13.2.48a, second case: tau - 1 = d/dv o M on polynomials; the 2-adic ratio of the test element.
(f) O_E = Z[i]: pi^4 = -4; the congruence step of the lift of the coordinate of the Lubin-Tate group; the Newton slope of the level-2 torsion.
"""
from fractions import Fraction as F
import random

fails = []
def check(name, cond):
    print(("PASS " if cond else "FAIL ") + name)
    if not cond:
        fails.append(name)

# ---------- polynomials over Q[w]/Phi_p(w): an element is a tuple of p-1 Fractions ----------
def phi(p):  # coefficients of Phi_p = 1 + w + ... + w^(p-1)
    return [F(1)] * p

def cyc_reduce(c, p):
    c = list(c) + [F(0)] * max(0, p - len(c))
    # reduce w^p = 1 first
    r = [F(0)] * p
    for i, a in enumerate(c):
        r[i % p] += a
    # then w^(p-1) = -(1 + ... + w^(p-2))
    top = r[p - 1]
    return tuple(r[i] - top for i in range(p - 1))

def cyc_mul(a, b, p):
    c = [F(0)] * (2 * p)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return cyc_reduce(c, p)

def cyc_pow_w(k, p):
    c = [F(0)] * p
    c[k % p] = F(1)
    return cyc_reduce(c, p)

def cyc_add(a, b):
    return tuple(x + y for x, y in zip(a, b))

def cyc_const(q, p):
    return tuple([F(q)] + [F(0)] * (p - 2))

# (a) p = 3 relation, symbolic in X1 with rho a formal unit: check coefficients of (1 + rho X)^3 - 1 divided by rho^3
from math import comb
p = 3
coeffs = {k: F(comb(p, k)) for k in range(1, p + 1)}  # coefficient of rho^k X^k
# X0 = sum_k C(p,k) rho^(k-p) X1^k : exponent of rho is k - p
rel = {k: (coeffs[k], k - p) for k in range(1, p + 1)}
check("(a) p=3 relation X0 = X1^3 + 3 rho^-1 X1^2 + 3 rho^-2 X1",
      rel == {1: (F(3), -2), 2: (F(3), -1), 3: (F(1), 0)})

# average over zeta in mu_p of (zeta x)^k : (1/p) sum_j w^(jk)
def avg_xk(k, p):
    s = cyc_const(0, p)
    for j in range(p):
        s = cyc_add(s, cyc_pow_w(j * k, p))
    return tuple(x / p for x in s)

for pp in (3, 5, 7):
    kills = all(avg_xk(k, pp) == cyc_const(0, pp) for k in range(1, pp))
    fixes = avg_xk(pp, pp) == cyc_const(1, pp) and avg_xk(0, pp) == cyc_const(1, pp)
    check(f"(a) p={pp}: the average kills x^k for 0<k<p and fixes 1 and x^p", kills and fixes)

# Avg(X^k) for X = (x - 1)/rho, p = 3: (x-1)^k = sum_j C(k,j) x^j (-1)^(k-j); average keeps j = 0 only (k < 3)
for k in range(3):
    val = sum((F(comb(k, j)) * F((-1) ** (k - j)) * (avg_xk(j, 3)[0] if avg_xk(j, 3)[1:] == (F(0),) else None))
              for j in range(k + 1))
    check(f"(a) p=3: Avg(X^{k}) = (-1)^{k} rho^-{k}", val == F((-1) ** k))

# (b) (g - 1) Q(g) = p modulo Phi_p(g)
for pp in (2, 3, 5, 7, 11, 13):
    if pp == 2:
        # Phi_2 = 1 + g, g = -1: (g-1)*g = 2
        ok = (-1 - 1) * (-1) == 2
    else:
        Q = cyc_const(0, pp)
        for b in range(pp):
            Q = cyc_add(Q, tuple(F(b) * x for x in cyc_pow_w(b, pp)))
        gm1 = cyc_add(cyc_pow_w(1, pp), cyc_const(-1, pp))
        ok = cyc_mul(gm1, Q, pp) == cyc_const(pp, pp)
    check(f"(b) p={pp}: (g-1) sum b g^b = p on the kernel", ok)

# (c) n! bound and Step 3 inequality
def vp_fact(n, p):
    s, q = 0, p
    while q <= n:
        s += n // q
        q *= p
    return s

for pp in (2, 3, 5, 7, 11, 13):
    ok1 = all(F(vp_fact(n, pp)) <= F(n - 1, pp - 1) for n in range(1, 3001))
    ok2 = all(F(-2 * n) + F(n - 1, pp - 1) <= F(-(n + 1)) for n in range(1, 3001))
    check(f"(c) p={pp}: v_p(n!) <= (n-1)/(p-1) and |l^n/n!| <= p^-(n+1), n <= 3000", ok1 and ok2)

# (d) p = 3, r = 3^-5: absolute values written as 3^(-e)
p = 3
e_r = F(5)
k0 = next(n for n in range(50) if e_r / p ** n < F(1, 2))       # r_n > 3^(-1/2)  <=>  e_r/3^n < 1/2
e_varpi = F(1) - (p - 1) * e_r / p ** k0                         # |varpi| = 3^-1 * r_k0^-(p-1)
check("(d) k0 = 3 for r = 3^-5", k0 == 3)
check("(d) |varpi| = 3^(-17/27) < 1", e_varpi == F(17, 27) and e_varpi > 0)
ok = True
for m in range(k0, k0 + 6):
    for n in range(1, 12):
        expo = (p - 1) * sum(e_r / p ** (m + j) for j in range(1, n + 1))   # composite norm = 3^(expo)
        ok &= expo == e_r * (F(1, p ** m) - F(1, p ** (m + n)))
        ok &= expo < e_r / p ** m < F(1, 2)                                   # < 1/r_m < 3^(1/2)
check("(d) composite bounds (p-1)sum = r^-(p^-m - p^-m-n) < 1/r_m < 3^(1/2)", ok)

# (e) tau - 1 = d/dv o M on polynomials, eps = 3/7
eps = F(3, 7)
def shift(h, e):  # h(v - e), h list of coefficients
    out = [F(0)] * len(h)
    for m, a in enumerate(h):
        for j in range(m + 1):
            out[j] += a * comb(m, j) * (-e) ** (m - j)
    return out
def deriv(h, times=1):
    for _ in range(times):
        h = [m * a for m, a in enumerate(h)][1:] + [F(0)]
    return h
def fact(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r
ok = True
for deg in range(0, 15):
    h = [F(0)] * 15
    h[deg] = F(1)
    lhs = [a - b for a, b in zip(shift(h, eps), h)]
    Mh = [F(0)] * 15
    for k in range(1, 16):
        dk = deriv(h, k - 1)
        c = (-eps) ** k / k / fact(k - 1)
        Mh = [x + c * y for x, y in zip(Mh, dk)]
    rhs = deriv(Mh, 1)
    ok &= lhs == rhs
check("(e) tau - 1 = d/dv o M on monomials of degree <= 14, eps = 3/7", ok)
def v2(x):
    x = F(x); n, d = x.numerator, x.denominator; v = 0
    while n % 2 == 0: n //= 2; v += 1
    while d % 2 == 0: d //= 2; v -= 1
    return v
check("(e) v_2(a_m/(m+1)) = -k for a_m = 2^k, m = 2^(2k) - 1, k = 1..12",
      all(v2(F(2 ** k, 2 ** (2 * k))) == -k for k in range(1, 13)))

# (f) Gaussian integers
def gmul(a, b): return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
def gadd(a, b): return (a[0] + b[0], a[1] + b[1])
def gsub(a, b): return (a[0] - b[0], a[1] - b[1])
PI = (1, 1)
def vpi(a):
    if a == (0, 0): return 10 ** 9
    v = 0
    while (a[0] + a[1]) % 2 == 0:
        a = ((a[0] + a[1]) // 2, (a[1] - a[0]) // 2); v += 1
    return v
def gpow(a, n):
    r = (1, 0)
    for _ in range(n): r = gmul(r, a)
    return r
check("(f) pi^4 = -4 in Z[i]", gpow(PI, 4) == (-4, 0))
def f(x): return gadd(gmul(PI, x), gmul(x, x))
random.seed(20261228)
ok = True
for _ in range(3000):
    k = random.randint(1, 8)
    x = (random.randint(-500, 500), random.randint(-500, 500))
    d = (random.randint(-500, 500), random.randint(-500, 500))
    xp = gadd(x, gmul(gpow(PI, k), d))
    ok &= vpi(gsub(f(x), f(xp))) >= k + 1
check("(f) x = x' mod pi^k  =>  f(x) = f(x') mod pi^(k+1), 3000 pairs, k = 1..8", ok)
# Newton polygon of X^2 + pi X + pi: points (0, v(pi)=1), (1, 1), (2, 0): lower hull from (0,1) to (2,0)
pts = [(0, vpi(PI)), (1, vpi(PI)), (2, 0)]
slope = F(pts[2][1] - pts[0][1], pts[2][0] - pts[0][0])
on_or_above = F(pts[1][1]) >= pts[0][1] + slope * (pts[1][0] - pts[0][0])
check("(f) level-2 torsion of pi X + X^2: both roots have v_pi = 1/2", -slope == F(1, 2) and on_or_above)
check("(f) v_pi(u_1) = 1 for the root u_1 = -pi of g = pi + X", vpi((-1, -1)) == 1)

print("ALL PASS" if not fails else f"{len(fails)} FAILED: {fails}")
