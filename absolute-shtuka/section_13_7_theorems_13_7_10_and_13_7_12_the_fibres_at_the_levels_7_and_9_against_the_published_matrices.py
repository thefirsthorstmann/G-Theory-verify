"""27 December 2026. Exact: integers, and congruences modulo 2^K in Z[zeta_4N].

The lift of the torus twist over a frame is X(xi) = xi P1 + xi^(-1) P2 with P1 = pi^(-1) e' G, P2 = pi (1 - e') G,
and its inverse is xi^(-1) P2' + xi P1' with P2' = pi G^(-1) e', P1' = pi^(-1) G^(-1) (1 - e'). At a level N the
ring is O_N = Z[w]/(Phi_4N) (x) Z_2, w = zeta_4N, i = w^N, s = zeta_2N = w^2, pi = 1 + i, and psi is the letter
sigma: w -> w^t, t = r modulo 2N, t = 1 modulo 4. This program does not use the other programs: the
stable lines are found from the matrix A = pi G by the map w -> (A21 + A22 sigma w)/(A11 + A12 sigma w).

Pinned, for N = 7 and 9, the sixteen matrices of the third turns, the twelve unit momenta modulo 2N and five
exponents r at each level (960 cases at each level):
- the two stable lines x, y; y - x a unit; the multipliers g_x (a unit) and pi^2 g_y; modulo pi,
  g_x = s^(-a) (1 + s^(2a)) and g_y = s^(-a) c' / (1 + c') with c' = sigma^(-1)(s^(2a))  (used in Theorem 13.7.13);
- e' A = A sigma(e'); e' A and adj(A) (1 - e') are divisible by 2, which is the integrality of P1 and P1'
  (P2 and P2' are integral because e' is; P1 P2' = e' and P2 P1' = 1 - e' are identities of the algebra);
- the published idempotent: e' = (1 + S)/2, S = (16 V + 5)/sqrt(-231), root = 5 mod 128 (N = 7), and
  S = (16 V - 1)/sqrt(-255), root = -1 mod 128 (N = 9), V the step, computed exactly over Z[w];
- for the inverse twist (Y' = sigma^(-1)(Y)^(-1), step V0): (1 + S0)/2 = 1 - e';
- sigma_2 (w -> w^t2, t2 = N + 2 modulo 2N, t2 = 1 modulo 4) fixes i and sends s to -s^2: it is the
  specialization of psi_2; the degree: sigma^k is the Frobenius sigma_2 for
  k = 2 (7, letter 3), k = -2 and 4 (7, letter 5), k = 1 (9, letter 2), k = -1 and 5 (9, letter 5), and for no
  k of smaller absolute value;
- the iterate: for odd integers c_1..c_k in place of the leg scalars xi_j/pi, the product of the k lifts is
  (C e' + C^(-1) (1 - e')) A sigma(A) ... sigma^(k-1)(A) / pi^k, C the product of the c_j.
"""
import sys, time
from math import gcd
K = 32; MOD = 1 << K
checks = fails = 0
def ck(c, what):
    global checks, fails
    checks += 1
    if not c:
        fails += 1
        if fails <= 12: print("FAIL", what)

def cyclo(n, _c={}):
    if n not in _c:
        p = [-1] + [0] * (n - 1) + [1]
        for d in range(1, n):
            if n % d == 0:
                q = cyclo(d); a = p[:]; out = [0] * (len(a) - len(q) + 1)
                for i in range(len(out) - 1, -1, -1):
                    out[i] = a[i + len(q) - 1]
                    for j, y in enumerate(q): a[i + j] -= out[i] * y
                assert not any(a); p = out
        _c[n] = p
    return _c[n]

class O:
    """Z[w]/(Phi_4N); mod = 2^K, or None for exact arithmetic over Z."""
    def __init__(s, N, mod):
        s.N, s.mod = N, mod; P = cyclo(4 * N); s.n = n = len(P) - 1
        s.red = []; v = [1] + [0] * (n - 1)                 # w^e for e = 0 .. 4N + 2n
        for e in range(4 * N + 2 * n):
            s.red.append(v); top = v[-1]; v = [0] + v[:-1]
            if top: v = [x - top * P[j] for j, x in enumerate(v)]
    def R(s, v): return [x % s.mod for x in v] if s.mod else v
    def w(s, e): return s.R(s.red[e % (4 * s.N)][:])
    def c(s, k): return s.R([k] + [0] * (s.n - 1))
    def add(s, a, b): return s.R([x + y for x, y in zip(a, b)])
    def sub(s, a, b): return s.R([x - y for x, y in zip(a, b)])
    def mul(s, a, b):
        n = s.n; t = [0] * (2 * n - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b): t[i + j] += x * y
        r = t[:n]
        for e in range(n, 2 * n - 1):
            if t[e]: r = [x + t[e] * y for x, y in zip(r, s.red[e])]
        return s.R(r)
    def sig(s, a, t):
        r = [0] * s.n
        for e, x in enumerate(a):
            if x: r = [u + x * y for u, y in zip(r, s.red[(e * t) % (4 * s.N)])]
        return s.R(r)
    def inv(s, a):                                          # a unit modulo 2: a^(2 (2^f - 1)) = 1 modulo 2, then Newton
        f = 1
        while pow(2, f, s.N) != 1: f += 1
        e = 2 * (2 ** f - 1) - 1; b = [x % 2 for x in a]; v = None
        for bit in bin(e)[2:]:
            if v is not None: v = [x % 2 for x in s.mul(v, v)]
            if bit == "1": v = b if v is None else [x % 2 for x in s.mul(v, b)]
        if [x % 2 for x in s.mul(v, b)] != [1] + [0] * (s.n - 1): raise ValueError("not a unit at 2")
        prec = 1; two = s.c(2)
        while prec < K: v = s.mul(v, s.sub(two, s.mul(a, v))); prec *= 2
        assert s.mul(a, v) == s.c(1); return v
    def unit(s, a):
        try: s.inv(a); return True
        except ValueError: return False

def mm(R, A, B): return [[R.add(R.mul(A[i][0], B[0][j]), R.mul(A[i][1], B[1][j])) for j in (0, 1)] for i in (0, 1)]
def ms(R, A, t): return [[R.sig(x, t) for x in row] for row in A]
def adj(R, A): z = R.c(0); return [[A[1][1], R.sub(z, A[0][1])], [R.sub(z, A[1][0]), A[0][0]]]
def sc(R, k, A): return [[R.mul(k, x) for x in row] for row in A]
def madd(R, A, B): return [[R.add(x, y) for x, y in zip(ra, rb)] for ra, rb in zip(A, B)]
def even(A): return all(x % 2 == 0 for row in A for e in row for x in e)
def cong(A, B, bits): return all((x - y) % (1 << bits) == 0 for ra, rb in zip(A, B) for a, b in zip(ra, rb) for x, y in zip(a, b))
def root(D, start):
    x = start % 256; assert (x * x - D) % 256 == 0
    for k in range(8, K + 4):
        if (x * x - D) % (1 << (k + 1)): x += 1 << (k - 1)
    assert (x * x - D) % (1 << (K + 3)) == 0; return x

def piF(R, e):                                              # pi F for F = (e0 + e1 i + e2 j + e3 k)/2: entries in {1, i, -1, -i}
    e0, e1, e2, e3 = e
    def g(x, y):                                            # (1 + i)(x + y i)/2
        re, im = (x - y) // 2, (x + y) // 2; return R.add(R.c(re), R.mul(R.c(im), R.w(R.N)))
    return [[g(e0, e1), g(e2, e3)], [g(-e2, e3), g(e0, -e1)]]

t0 = time.time()
PUB = {(7, 3): (2,), (7, 5): (-2, 4), (9, 2): (1,), (9, 5): (-1, 5)}
for N, runs in ((7, ((3, 3), (101, 3), (59, 3), (47, 5), (5, 5))), (9, ((11, 2), (101, 2), (47, 2), (59, 5), (5, 5)))):
    R = O(N, MOD); Z = O(N, None); one = R.c(1); I = R.w(N); pib = R.sub(one, I)
    t2 = next(t for t in range(1, 4 * N, 4) if (t - N - 2) % (2 * N) == 0)
    rt = root(-231, 5) if N == 7 else root(-255, 255); rinv = pow(rt, -1, MOD); shift = 5 if N == 7 else -1
    ck(R.sig(R.w(2), t2) == R.sub(R.c(0), R.w(4)) and R.sig(I, t2) == I, "psi_2(s) = -s^2 specializes to the Frobenius fixing i")
    ncase = 0
    for r, letter in runs:
        assert r % N == letter
        t = next(u for u in range(1, 4 * N, 4) if (u - r) % (2 * N) == 0); ti = pow(t, -1, 4 * N)
        for k in range(-6, 7):                              # the degrees: sigma^k = sigma_2
            if k: ck((pow(t, k, 4 * N) == t2) == (k in [d + 6 * j for d in PUB[(N, letter)][:1] for j in (-1, 0, 1)]),
                     "degree %d at level %d letter %d" % (k, N, letter))
        ck(all(pow(t, k, 4 * N) == t2 for k in PUB[(N, letter)]), "published degrees")
        for e in [(a, b, c, d) for a in (1, -1) for b in (1, -1) for c in (1, -1) for d in (1, -1)]:
            f = piF(R, e); fz = piF(Z, e)
            for a in range(1, 2 * N):
                if gcd(a, N) != 1: continue
                ncase += 1; tag = "N=%d r=%d F=%s a=%d" % (N, r, e, a)
                A = [[R.mul(f[i][0], R.w(-2 * a)), R.mul(f[i][1], R.w(2 * a))] for i in (0, 1)]
                Az = [[Z.mul(fz[i][0], Z.w(-2 * a)), Z.mul(fz[i][1], Z.w(2 * a))] for i in (0, 1)]
                x = R.mul(f[1][0], R.inv(f[0][0]))
                for _ in range(K + 2):
                    sx = R.sig(x, t)
                    x = R.mul(R.add(A[1][0], R.mul(A[1][1], sx)), R.inv(R.add(A[0][0], R.mul(A[0][1], sx))))
                cp = R.sig(R.w(4 * a), ti)                  # sigma^(-1)(s^(2a))
                y = R.sub(R.c(0), R.mul(R.inv(cp), R.mul(f[0][0], R.inv(f[0][1]))))
                for _ in range(K + 2):
                    wv = R.mul(R.sub(R.mul(y, A[0][0]), A[1][0]), R.inv(R.sub(A[1][1], R.mul(y, A[0][1]))))
                    y = R.sig(wv, ti)
                d = R.sub(y, x); ck(R.unit(d), tag + " y - x unit"); di = R.inv(d)
                gx = R.add(A[0][0], R.mul(A[0][1], R.sig(x, t))); py = R.add(A[0][0], R.mul(A[0][1], R.sig(y, t)))
                ck(R.add(A[1][0], R.mul(A[1][1], R.sig(x, t))) == R.mul(gx, x) and R.unit(gx), tag + " x-line")
                ck(R.add(A[1][0], R.mul(A[1][1], R.sig(y, t))) == R.mul(py, y) and all(v % 2 == 0 for v in py), tag + " y-line")
                half = [v // 2 for v in py]; gy = R.mul(half, R.sub(R.c(0), I))      # py = 2 i g_y, so g_y = -i py/2 (mod 2^(K-1))
                ck(R.unit(gy), tag + " g_y unit")
                tx = R.sub(gx, R.mul(R.w(-2 * a), R.add(one, R.w(4 * a))))
                ty = R.sub(R.mul(gy, R.add(one, cp)), R.mul(R.w(-2 * a), cp))
                ck(all(v % 2 == 0 for v in R.mul(pib, tx)) and all(v % 2 == 0 for v in R.mul(pib, ty)), tag + " residues of g_x, g_y")
                ep = [[R.mul(di, R.sub(R.c(0), x)), di], [R.mul(di, R.sub(R.c(0), R.mul(x, y))), R.mul(di, y)]]
                em = [[R.sub(one, ep[0][0]), R.sub(R.c(0), ep[0][1])], [R.sub(R.c(0), ep[1][0]), R.sub(one, ep[1][1])]]
                ck(mm(R, ep, A) == mm(R, A, ms(R, ep, t)), tag + " e' A = A sigma(e')")
                eA = mm(R, ep, A); sem = ms(R, em, t); aA = adj(R, A); seA = mm(R, sem, aA)
                ck(even(eA) and even(seA), tag + " P1 and P1' integral")
                # the published idempotent; the step exactly: pi^6 V = A sigma(A) ... sigma^5(A), 8 V = i pi^6 V
                W = Az; Bz = Az
                for _ in range(5): Bz = ms(Z, Bz, t); W = mm(Z, W, Bz)
                V8 = [[Z.mul(Z.w(N), W[i][j]) for j in (0, 1)] for i in (0, 1)]
                tr = Z.add(V8[0][0], V8[1][1]); ck(tr == Z.c(-5 if N == 7 else 1), tag + " trace of 8V")
                S1 = [[R.add(R.mul(R.c(rinv), R.add(R.mul(R.c(2), R.R(V8[i][j])), R.c(shift if i == j else 0))), R.c(1 if i == j else 0))
                       for j in (0, 1)] for i in (0, 1)]
                ck(cong(S1, sc(R, R.c(2), ep), K - 2), tag + " e' = (1 + S)/2")
                A1 = ms(Z, adj(Z, Az), ti); W0 = A1; Bz = A1
                for _ in range(5): Bz = ms(Z, Bz, ti); W0 = mm(Z, W0, Bz)
                S0 = [[R.add(R.mul(R.c(rinv), R.add(R.mul(R.c(2), R.R(Z.mul(Z.w(N), W0[i][j]))), R.c(shift if i == j else 0))), R.c(1 if i == j else 0))
                       for j in (0, 1)] for i in (0, 1)]
                ck(cong(S0, sc(R, R.c(2), em), K - 2), tag + " (1 + S0)/2 = 1 - e' for the inverse twist")
                kk = max(PUB[(N, letter)]); cs = [3 + 2 * ((7 * j + a) % 11) for j in range(kk)]; C = 1
                prod = None; Ak = None; B = A
                for j, cj in enumerate(cs):
                    C = C * cj % MOD
                    Xj = madd(R, sc(R, R.c(cj), mm(R, ms(R, ep, pow(t, j, 4 * N)), B)), sc(R, R.c(pow(cj, -1, MOD)), mm(R, ms(R, em, pow(t, j, 4 * N)), B)))
                    prod = Xj if prod is None else mm(R, prod, Xj); Ak = B if Ak is None else mm(R, Ak, B); B = ms(R, B, t)
                ck(prod == madd(R, sc(R, R.c(C), mm(R, ep, Ak)), sc(R, R.c(pow(C, -1, MOD)), mm(R, em, Ak))), tag + " the product of %d lifts" % kk)
    print("level %d: %d cases, %d checks so far, %d failures, %.0f s" % (N, ncase, checks, fails, time.time() - t0)); sys.stdout.flush()
print("ALL CHECKS HOLD" if fails == 0 else "FAILURES: %d" % fails)
sys.exit(0 if fails == 0 else 1)
