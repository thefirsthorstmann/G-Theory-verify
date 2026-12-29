"""The two places of Q(zeta_28) over 2, P+ and P-, and the pi-adic valuation there (27 December 2026).
Completion: O = W(F_8)[i], W(F_8) = Z_2[t]/(t^3 + t + 1), computed modulo 2^N.  zeta_7 -> x, the Teichmuller lift of
t (a root of the 2-adic factor of Phi_7 reducing to T^3 + T + 1), at P+; zeta_7 -> x^-1 = x^6 at P- (T^3 + T^2 + 1),
the places of version 8, Proposition 13.1.45(ii).  zeta_28 = -i zeta_7^2 (Remark 9.26).  w = sqrt(-231) -> rho, the
2-adic root congruent to 5 modulo 128 (Proposition 9.18'), or -rho.  pi = 1 + i, v_pi(2) = 2:
v_pi(alpha + beta i) = min(2 v_2(alpha - beta), 2 v_2(beta) + 1) for alpha, beta in the unramified W(F_8)[1/2]."""
from fractions import Fraction as Fr
N = 256; MOD = 1 << N
def r_mul(a, b):                        # in (Z/2^N)[t]/(t^3 + t + 1): t^3 = -t - 1, t^4 = -t^2 - t
    c = [0] * 5
    for i in range(3):
        for j in range(3): c[i + j] += a[i] * b[j]
    c[1] -= c[4]; c[2] -= c[4]; c[0] -= c[3]; c[1] -= c[3]
    return [c[0] % MOD, c[1] % MOD, c[2] % MOD]
def r_pow(a, e):
    r = [1, 0, 0]
    while e:
        if e & 1: r = r_mul(r, a)
        a = r_mul(a, a); e >>= 1
    return r
X = [0, 1, 0]
for _ in range(N + 2): X = r_pow(X, 8)            # Teichmuller lift of t
assert r_pow(X, 7) == [1, 0, 0] and X != [1, 0, 0]
_phi7 = [0, 0, 0]
for k in range(7): _phi7 = [(u + v) % MOD for u, v in zip(_phi7, r_pow(X, k))]
assert _phi7 == [0, 0, 0]
def _sqrt_m231():
    a = -231; r = 5
    for k in range(3, N + 4):
        if (r * r - a) % (1 << (k + 1)): r += 1 << (k - 1)
    assert (r * r - a) % (1 << (N + 2)) == 0
    if r % 128 != 5: r = -r
    return r % MOD
RHO = _sqrt_m231()
assert RHO % 128 == 5
# image of z^j = (-i x^2)^j or (-i x^-2)^j as (alpha_j, beta_j): (-i)^j = 1, -i, -1, i
def _zimg(xx):
    out = []
    for j in range(12):
        p = r_pow(xx, 2 * j); s = j % 4
        z0 = [0, 0, 0]; neg = [(-v) % MOD for v in p]
        out.append({0: (p, z0), 1: (z0, neg), 2: (neg, z0), 3: (z0, p)}[s])
    return out
ZIMG = {"P+": _zimg(X), "P-": _zimg(r_pow(X, 6))}
def _v2int(n):
    n %= MOD
    if n == 0: return N
    v = 0
    while n % 2 == 0: n //= 2; v += 1
    return v
def val(el, place, sign=1):
    """pi-adic valuation of el = a + b w (the class K of the field module) at place, with w -> sign*rho.  Returns (v, reliable)."""
    terms = []
    for coeffs, mult in ((el.a, 1), (el.b, sign * RHO)):
        for j, c in enumerate(coeffs):
            if c: terms.append((Fr(c), j, mult))
    if not terms: return (10 ** 9, True)
    E = 0
    for c, j, mult in terms:
        d = c.denominator; e = 0
        while d % 2 == 0: d //= 2; e += 1
        E = max(E, e)
    al = [0, 0, 0]; be = [0, 0, 0]
    for c, j, mult in terms:
        d = c.denominator; e = 0
        while d % 2 == 0: d //= 2; e += 1
        k = c.numerator * pow(d, -1, MOD) * (1 << (E - e)) * mult % MOD
        a_j, b_j = ZIMG[place][j]
        al = [(u + k * v) % MOD for u, v in zip(al, a_j)]; be = [(u + k * v) % MOD for u, v in zip(be, b_j)]
    va = min(_v2int(u - v) for u, v in zip(al, be)); vb = min(_v2int(v) for v in be)
    v = min(2 * va, 2 * vb + 1) - 2 * E
    return (v, v < 2 * (N - E) - 40)
def mval(M, place, sign=1):
    """least valuation of the entries of a 2x2 matrix over K; asserts the precision suffices."""
    vs = [val(M[r][c], place, sign) for r in range(2) for c in range(2)]
    v = min(x[0] for x in vs)
    assert all(ok or x >= 10 ** 8 for x, ok in vs) or v < 100, "precision"
    return v
