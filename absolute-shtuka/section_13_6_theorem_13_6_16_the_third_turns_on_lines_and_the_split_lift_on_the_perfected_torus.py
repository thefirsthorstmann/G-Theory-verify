#!/usr/bin/env python3
"""27 December 2026. Checks for Lemmas 13.6.10 and 13.6.11 and Theorems 13.6.15 and 13.6.16.

Exact arithmetic in R = (Z/2^M)[w]/Phi_4N(w), w = zeta_4N, i = w^N, s = zeta_2N = w^2, pi = 1 + i, pi^2 = 2i.
Pinned: (1) each of the sixteen matrices of the eight third turns has pi*F with entries in mu_4, factors as
A diag(e1/pi, e2 pi) B with l, rho in mu_4, e1 e2 = 1; (2) G~ (1, w) = e1 s^a (c + rho w) (1, M(w)) with
M(w) = l + kappa pi^2 w/(c + rho w); (3) at each level the two iterations converge, x = l mod 2,
y = -sigma^-1(c)/rho mod 2, y - x a unit, the two lines are stable with multipliers unit/pi and pi*unit;
(4) the step has valuations -n and n on them and pi^n tr V is a unit; (5) e' G~ = G~ sigma(e'), e' G~ = 0 mod 2;
(6) comparison with tr(8V) = -5, 1 of Proposition 9.3 and with (1 +- S)/2. Levels 7, 9 and five others."""
import itertools, math
M = 28; MOD = 1 << M; FAILS = 0; CHECKS = 0
def ok(c, msg=""):
    global FAILS, CHECKS
    CHECKS += 1
    if not c: FAILS += 1; print("FAIL", msg)
def cyclo(n):  # integer coefficients, low degree first
    num, den = [1], [1]
    def mul(p, d, sgn):  # p * (x^d - 1)
        q = [0] * (len(p) + d)
        for k, v in enumerate(p): q[k + d] += v; q[k] -= v
        return q
    for d in range(1, n + 1):
        if n % d == 0:
            mu = mobius(n // d)
            if mu == 1: num = mul(num, d, 1)
            if mu == -1: den = mul(den, d, 1)
    q = [0] * (len(num) - len(den) + 1); r = num[:]
    for k in range(len(q) - 1, -1, -1):
        q[k] = r[k + len(den) - 1] // den[-1]
        for j, v in enumerate(den): r[k + j] -= q[k] * v
    assert not any(r); return q
def mobius(n):
    m, p, res = n, 2, 1
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0: return 0
            res = -res
        p += 1
    return -res if m > 1 else res
class Lev:
    def __init__(s, N, r):
        s.N, s.L = N, 4 * N; s.phi = cyclo(4 * N); s.d = len(s.phi) - 1
        s.R = r % (2 * N) if (r % (2 * N)) % 4 == 1 else r % (2 * N) + 2 * N
        s.Rinv = pow(s.R, -1, s.L); s.f = next(k for k in range(1, 99) if pow(2, k, N) == 1)
        s.n = next(k for k in range(1, 99) if pow(s.R, k, s.L) == 1)
        s.one = s.mono(0); s.I = s.mono(N); s.pi = s.add(s.one, s.I)
    def red(s, p):
        p = p[:] + [0] * max(0, s.d - len(p))
        for k in range(len(p) - 1, s.d - 1, -1):
            c = p[k]
            if c:
                for j in range(s.d + 1): p[k - s.d + j] -= c * s.phi[j]
        return tuple(v % MOD for v in p[:s.d])
    def mono(s, e): p = [0] * s.L; p[e % s.L] = 1; return s.red(p)
    def add(s, a, b): return tuple((x + y) % MOD for x, y in zip(a, b))
    def sub(s, a, b): return tuple((x - y) % MOD for x, y in zip(a, b))
    def sc(s, k, a): return tuple((k * x) % MOD for x in a)
    def mul(s, a, b):
        p = [0] * (2 * s.d)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b): p[i + j] += x * y
        return s.red(p)
    def sig(s, a, R=None):
        p = [0] * s.L
        for k, v in enumerate(a): p[(k * (R or s.R)) % s.L] += v
        return s.red(p)
    def pw(s, a, e):
        r = s.one
        while e:
            if e & 1: r = s.mul(r, a)
            a = s.mul(a, a); e >>= 1
        return r
    def inv(s, u):  # None if not a unit
        v = s.pw(u, 2 ** s.f - 2)
        for _ in range(8): v = s.mul(v, s.sub(s.sc(2, s.one), s.mul(u, v)))
        return v if s.mul(u, v) == s.one else None
    def even(s, a, k=1): return all(x % (1 << k) == 0 for x in a)
    def half(s, a, k=1): return tuple((x >> k) for x in a)   # exact division by 2^k, result mod 2^(M-k)
def mm(R, A, B): return [[R.add(R.mul(A[i][0], B[0][j]), R.mul(A[i][1], B[1][j])) for j in (0, 1)] for i in (0, 1)]
def turns():  # pi*F as Gaussian units (re, im), from F = (e0 + e1 i sx + e2 i sy + e3 i sz)/2
    out = []
    for e0, e1, e2, e3 in itertools.product((1, -1), repeat=4):
        F2 = [[complex(e0, e3), complex(e2, e1)], [complex(-e2, e1), complex(e0, -e3)]]  # 2F
        out.append([[v * (1 + 1j) / 2 for v in row] for row in F2])
    return out
U4 = {1: 0, 1j: 1, -1: 2, -1j: 3}
print("Section 1. The sixteen matrices of the eight third turns")
T = turns(); data = []
for Ft in T:
    ok(all(v in U4 for row in Ft for v in row), "entries of pi*F in mu_4")
    e1 = Ft[0][0]; rho = Ft[0][1] / e1; l = Ft[1][0] / e1; e2 = (Ft[1][1] - l * rho * e1) / 2j
    ok(rho in U4 and l in U4 and e2 in U4 and e1 * e2 == 1, "l, rho in mu_4, e1 e2 = 1")
    ok(Ft[1][1] == l * rho * e1 + e2 * 2j, "factorization"); data.append((e1, rho, l, e2, e2 / e1))
print("  kappa values:", sorted({str(d[4]) for d in data}), " (l, rho) pairs:", len({(d[1], d[2]) for d in data}))
def run(N, r, a, d, tag):
    R = Lev(N, r); e1, rho, l, e2, kap = d; g = lambda u: R.mono(N * U4[u])
    E1, RHO, Lc, KAP = g(e1), g(rho), g(l), g(kap); s = lambda e: R.mono(2 * e)
    c = s(-2 * a); two_i = R.sc(2, R.I)
    Gt = mm(R, [[g(e1), R.mul(g(e1), RHO)], [R.mul(Lc, g(e1)), R.add(R.mul(R.mul(Lc, RHO), g(e1)), R.mul(g(e2), two_i))]],
            [[s(-a), R.sc(0, R.one)], [R.sc(0, R.one), s(a)]])            # G~ = pi F E_s(a)
    def Mob(w):
        den = R.inv(R.add(c, R.mul(RHO, w)))
        return None if den is None else R.add(Lc, R.mul(R.mul(KAP, two_i), R.mul(w, den)))
    def Minv(v):
        den = R.inv(R.sub(R.mul(KAP, two_i), R.mul(RHO, R.sub(v, Lc))))
        return None if den is None else R.mul(R.mul(c, R.sub(v, Lc)), den)
    x = Lc; y = R.sig(R.sub(R.sc(0, c), R.mul(c, R.inv(RHO))), R.Rinv)
    for _ in range(M + 4): x = Mob(R.sig(x)); y = R.sig(Minv(y), R.Rinv)
    ok(x == Mob(R.sig(x)) and R.sig(y) == Minv(y), tag + " fixed points")
    ok(R.even(R.sub(x, Lc)) and R.even(R.add(R.sig(y), R.mul(c, R.inv(RHO)))), tag + " congruences mod pi^2")
    dyx = R.inv(R.sub(y, x)); ok(dyx is not None, tag + " y - x unit")
    for w, want in ((R.sig(x), x), (R.sig(y), y), (R.add(x, R.sc(2, s(3))), None)):   # Lemma 13.6.10 at three points
        f1 = R.mul(R.mul(E1, s(a)), R.add(c, R.mul(RHO, w))); v0 = R.add(Gt[0][0], R.mul(Gt[0][1], w))
        v1 = R.add(Gt[1][0], R.mul(Gt[1][1], w)); tgt = want if want is not None else Mob(w)
        ok(v0 == f1 and v1 == R.mul(f1, tgt), tag + " G~(1,w) = e1 s^a (c + rho w)(1, M(w))")
    fx = R.add(c, R.mul(RHO, R.sig(x))); fy = R.add(c, R.mul(RHO, R.sig(y)))
    ok(R.inv(fx) is not None and R.even(fy) and R.inv(R.pw(R.half(fy), 1)) is not None, tag + " multipliers 1/pi, pi")
    V = Gt; S = Gt
    for _ in range(R.n - 1): S = [[R.sig(v) for v in row] for row in S]; V = mm(R, V, S)
    mx = R.add(V[0][0], R.mul(V[0][1], x)); my = R.add(V[0][0], R.mul(V[0][1], y))
    ok(R.add(V[1][0], R.mul(V[1][1], x)) == R.mul(mx, x) and R.add(V[1][0], R.mul(V[1][1], y)) == R.mul(my, y), tag + " eigenlines of the step")
    ok(R.inv(mx) is not None and R.even(my, R.n) and R.inv(R.half(my, R.n)) is not None, tag + " valuations -n, n")
    ok(R.inv(R.add(V[0][0], V[1][1])) is not None, tag + " pi^n tr V unit")
    ep = [[R.mul(dyx, R.sub(R.sc(0, x), x)), dyx], [R.mul(dyx, R.sub(R.sc(0, x), R.mul(x, y))), R.mul(dyx, y)]]
    L1 = mm(R, ep, Gt); L2 = mm(R, Gt, [[R.sig(v) for v in row] for row in ep])
    ok(L1 == L2 and all(R.even(v) for row in L1 for v in row), tag + " e'G~ = G~ sigma(e') = 0 mod pi^2")
    return R, V, ep
print("Section 2. Levels, letters, momenta: both iterations, the lines, the step")
extra = {}
for N, rs in ((7, (3, 5, 101, 47)), (9, (11, 5, 101, 47)), (5, (3, 7)), (11, (3, 7)), (13, (5, 7)), (15, (7, 11)), (21, (5, 11))):
    for r in rs:
        for a in [a for a in range(-3, 8) if a % N]:
            for k, d in enumerate(data):
                R, V, ep = run(N, r, a, d, "N=%d r=%d a=%d F#%d" % (N, r, a, k))
                if N in (7, 9) and R.n == 6 and math.gcd(a, N) == 1:
                    I8V = [[R.mul(R.I, v) for v in row] for row in V]; tr = R.add(I8V[0][0], I8V[1][1])
                    t0 = tr[0] if tr[0] < MOD // 2 else tr[0] - MOD
                    key = (N, t0 if not any(tr[1:]) else "non-integer"); extra[key] = extra.get(key, 0) + 1
                    D, t5, root = ((-231, 5, 5) if N == 7 else (-255, -1, -1)); rt = root % 8
                    for kk in range(3, M):
                        if (rt * rt - D) % (1 << (kk + 1)): rt += 1 << (kk - 1)
                    ok((rt * rt - D) % (1 << (M - 1)) == 0 and (rt - root) % 128 == 0, "2-adic root")
                    lhs = [[R.sc(rt, R.sub(R.sc(2, ep[i][j]), R.sc(int(i == j), R.one))) for j in (0, 1)] for i in (0, 1)]
                    rhs = [[R.add(R.sc(2, I8V[i][j]), R.sc(t5 * int(i == j), R.one)) for j in (0, 1)] for i in (0, 1)]
                    h = lambda X: tuple(tuple(v % (1 << (M - 2)) for v in e) for row in X for e in row)
                    sg = "+" if h(lhs) == h(rhs) else ("-" if h(lhs) == h([[R.sc(-1, v) for v in row] for row in rhs]) else "mixed")
                    extra[(N, "e' = (1 %s S)/2" % sg)] = extra.get((N, "e' = (1 %s S)/2" % sg), 0) + 1
print("Section 3. Comparison with version 8 (tr(8V) and the idempotents of the step), walks with n = 6")
for k in sorted(extra, key=str): print("  ", k, extra[k])
print("CHECKS:", CHECKS, " FAILS:", FAILS)
