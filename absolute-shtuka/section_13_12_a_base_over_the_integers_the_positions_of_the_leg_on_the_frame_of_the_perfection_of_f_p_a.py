"""28 December 2026. The positions of Proposition 13.12.13(iv) on the algebraic frame
R0 = perfection of F_p[a].

Setting.  psi(s) = c s^p + c' s^q on Z[s], c = 1, c' = 0 mod p and c = 0, c' = 1 mod q.  A map of bases from
(Spec W(R0), phi) is s -> u(a0), the fixed point of u -> phi^-1(P(u)) with reduction a0 (13.12.13(iv)).  For the
branch V(s - p) to take the position a on this frame, (u(a0) - p) must equal (p - [a]); modulo p this forces
a0 = lambda.a with lambda in F_p^x (the units of R0 are F_p^x), and then (by the ring map theta: W(R0) -> O_C,
[a^(1/p^n)] -> p^(1/p^n), C the completion of Q_p(p^(1/p^infinity)), which kills p - [a]) it forces theta(u(lambda a)) = p.

Computation (exact, integers modulo p^N).  W(R0)/p^N = (Z/p^N)[T^(1/p^infinity)] with T = [a] and phi(T^e) = T^(pe).
The fixed point is reached modulo p^N after N iterations from [lambda].T.  theta is evaluated in
Z_p[w]/p^N, w = p^(1/p^K) (Eisenstein, so Z/p^N[X]/(X^(p^K) - p) embeds in O_C/p^N).  The program prints, for each
lambda, the valuation of the lowest term of theta(u) - p, or that it vanishes modulo p^N.

PREDICTIONS (registered before the first run):
 - every case: lambda != 1 gives valuation exactly 1 (theta(u) - p = ([lambda] - 1)p + higher terms);
 - (p, q, c, c') = (5, 3, 6, 10), lambda = 1: valuation 8/5 (the term p.[(c'/p) a^(3/5)] of the second Witt component);
 - (3, 5, 10, 6) and (2, 3, 3, 4), lambda = 1: no prediction; computed.
"""
from fractions import Fraction as Fr

def mul(A, B, mod):
    out = {}
    for e1, c1 in A.items():
        for e2, c2 in B.items():
            e = e1 + e2; out[e] = (out.get(e, 0) + c1 * c2) % mod
    return {e: c for e, c in out.items() if c}

def power(A, n, mod):
    R = {Fr(0): 1}; X = A
    while n:
        if n & 1: R = mul(R, X, mod)
        X = mul(X, X, mod); n >>= 1
    return R

def teich(lam, p, N):
    t = lam % p**N
    for _ in range(N + 1): t = pow(t, p, p**N)
    return t

def fixed_point(p, q, c, cp, lam, N):
    mod = p**N
    u = {Fr(1): teich(lam, p, N)}
    for _ in range(N + 1):
        up = power(u, p, mod); uq = power(u, q, mod)
        P = {}
        for e, v in up.items(): P[e] = (P.get(e, 0) + c * v) % mod
        for e, v in uq.items(): P[e] = (P.get(e, 0) + cp * v) % mod
        u = {e / p: v for e, v in P.items() if v}
    return u

def vp(n, p):
    k = 0
    while n % p == 0: n //= p; k += 1
    return k

def theta_minus_p(u, p, N):
    mod = p**N
    K = 0
    for e in u:
        d = e.denominator
        while d % p == 0: d //= p
        assert d == 1
        K = max(K, vp(e.denominator, p) if e.denominator > 1 else 0)
    P = p**K
    vec = {}
    for e, v in u.items():
        j = int(e * P); d, r = divmod(j, P)
        vec[r] = (vec.get(r, 0) + v * pow(p, d, mod)) % mod
    vec[0] = (vec.get(0, 0) - p) % mod
    vals = [Fr(vp(v, p)) + Fr(r, P) for r, v in vec.items() if v]
    return (min(vals) if vals else None), len(u), K

for (p, q, c, cp, N) in [(5, 3, 6, 10, 3), (3, 5, 10, 6, 4), (2, 3, 3, 4, 6), (3, 2, 4, 3, 4)]:
    assert c % p == 1 % p and cp % p == 0 and c % q == 0 and cp % q == 1 % q
    for lam in range(1, p):
        u = fixed_point(p, q, c, cp, lam, N)
        # sanity: the fixed-point equation holds modulo p^N
        mod = p**N
        P = {}
        for e, v in power(u, p, mod).items(): P[e] = (P.get(e, 0) + c * v) % mod
        for e, v in power(u, q, mod).items(): P[e] = (P.get(e, 0) + cp * v) % mod
        P = {e: v for e, v in P.items() if v}
        phiu = {e * p: v for e, v in u.items()}
        val, nterms, K = theta_minus_p(u, p, N)
        print("p=%d q=%d c=%d c'=%d N=%d lambda=%d: P(u)=phi(u) mod p^N: %s; terms %d; denominators p^%d; "
              "theta(u)-p: %s" % (p, q, c, cp, N, lam, P == phiu, nterms, K,
                                  ("valuation %s (exact below N)" % val) if val is not None and val < N else "zero modulo p^N"))
