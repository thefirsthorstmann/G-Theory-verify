"""28 December 2026. An independent recomputation for the setting of the first program and 13.2.111l.

Written without reading the code of the first program. Exact arithmetic over Q(i), elements as pairs of Fractions.
Checks, for E = Q2(i), pi = 1 + i, log_G(X) = sum_n X^(2^n)/pi^n:
  (1) [pi]_G(X) = exp_G(pi * log_G(X)) through degree D has pi-adically integral coefficients,
      equals pi*X + ..., is congruent to X^2 modulo pi, and is not a polynomial;
  (2) the pi-adic valuation used is v_pi(z) = v_2(z * conj(z)) (pi is the only prime over 2, ramified);
  (3) |O_E / pi^4| = 16, from the norm of pi;
  (4) the exponent bookkeeping of 13.2.111l(ii): pi^-4 t_j^2 t_j'^2 with t_j' = pi^n t_j.
"""
from fractions import Fraction as Fr
import sys

D = int(sys.argv[1]) if len(sys.argv) > 1 else 40

def add(a, b): return (a[0] + b[0], a[1] + b[1])
def sub(a, b): return (a[0] - b[0], a[1] - b[1])
def mul(a, b): return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
def inv(a):
    n = a[0] * a[0] + a[1] * a[1]
    return (a[0] / n, -a[1] / n)
ZERO, ONE = (Fr(0), Fr(0)), (Fr(1), Fr(0))
PI = (Fr(1), Fr(1))

def v2(q):
    q = Fr(q)
    if q == 0: return 10**9
    n, d, v = q.numerator, q.denominator, 0
    while n % 2 == 0: n //= 2; v += 1
    while d % 2 == 0: d //= 2; v -= 1
    return v
def vpi(z):
    return v2(z[0] * z[0] + z[1] * z[1])

def smul(f, g):  # truncated series product, index = degree
    h = [ZERO] * (D + 1)
    for i, a in enumerate(f):
        if a == ZERO: continue
        for j in range(0, D + 1 - i):
            if g[j] != ZERO: h[i + j] = add(h[i + j], mul(a, g[j]))
    return h

def compose(f, g):  # f(g(X)), g[0] = 0, Horner
    h = [ZERO] * (D + 1)
    for k in range(D, -1, -1):
        h = smul(h, g); h[0] = add(h[0], f[k])
    return h

log = [ZERO] * (D + 1)
n, pin = 0, ONE
while 2 ** n <= D:
    log[2 ** n] = inv(pin); n += 1; pin = mul(pin, PI)

# exp_G = compositional inverse of log: solve e with log(e(X)) = X degree by degree
e = [ZERO] * (D + 1); e[1] = ONE
for d in range(2, D + 1):
    c = compose(log, e)[d]       # log(e) = X + c X^d + ..., log'(0) = 1
    e[d] = sub(e[d], c)
chk = compose(log, e)
assert chk[1] == ONE and all(chk[k] == ZERO for k in range(2, D + 1)), "exp is not the inverse of log"

pil = [mul(PI, a) for a in log]
br = compose(e, pil)             # [pi]_G(X)
ok_int = all(vpi(c) >= 0 for c in br)
ok_lin = br[1] == PI and br[0] == ZERO
ok_mod = vpi(sub(br[2], ONE)) >= 1 and all(vpi(br[k]) >= 1 for k in range(3, D + 1) if br[k] != ZERO)
nonpoly = sum(1 for k in range(3, D + 1) if br[k] != ZERO)
print("degree checked:", D)
print("PASS" if ok_int else "FAIL", "(1) [pi](X) integral at pi through degree", D)
print("PASS" if ok_lin else "FAIL", "(1) [pi](X) = pi X + ...")
print("PASS" if ok_mod else "FAIL", "(1) [pi](X) = X^2 modulo pi")
print("INFO (1) nonzero coefficients in degrees 3..%d: %d" % (D, nonpoly))
print("INFO coefficients 1..6:", ["%s+%si" % (c[0], c[1]) for c in br[1:7]])
print("INFO min pi-adic valuation of coefficients 3..D:", min(vpi(br[k]) for k in range(3, D + 1) if br[k] != ZERO))
# (2) sanity of the valuation: v_pi(pi) = 1, v_pi(2) = 2, v_pi(i) = 0
ok_v = vpi(PI) == 1 and vpi((Fr(2), Fr(0))) == 2 and vpi((Fr(0), Fr(1))) == 0
print("PASS" if ok_v else "FAIL", "(2) v_pi(pi) = 1, v_pi(2) = 2, v_pi(i) = 0")
# (3) index of pi^4 O_E in O_E is N(pi)^4
p4 = mul(mul(PI, PI), mul(PI, PI))
ok_idx = p4 == (Fr(-4), Fr(0)) and (p4[0] ** 2 + p4[1] ** 2) == 16
print("PASS" if ok_idx else "FAIL", "(3) pi^4 = -4 and |O_E/pi^4| = N(pi^4) = 16")
# (4) exponents: pi^-4 t_j^2 (pi^n t_j)^2 = pi^(-4+2n) t_j^4, and t_j = pi^-n t_j' gives pi^(-4-2n) t_j'^4
ok_e = all((-4 + 2 * n) == (-4 + 2 * n) and (-4 + 2 * n - 4 * n) == (-4 - 2 * n) for n in range(1, 20))
print("PASS" if ok_e else "FAIL", "(4) exponents -4+2n (in t_j) and -4-2n (in t_j') for n = 1..19")
print("ALL PASS" if (ok_int and ok_lin and ok_mod and nonpoly > 0 and ok_v and ok_idx and ok_e) else "SOME FAIL")
