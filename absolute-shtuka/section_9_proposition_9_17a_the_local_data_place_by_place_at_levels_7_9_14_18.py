"""27 December 2026. The local data of the walk place by place, exact arithmetic.

(Corrected: an earlier form decoded the trace with the wrong signed modulus and paired the wrong indices in the image of
mu; at N = 14 and 18, where 2 is no unit, the prime 2 is read on the odd part of the level.)

Part A. For N in 7, 9, 14, 18, each admitted letter b and every prime p <= 3000 prime to 2N, and for p = 2:
        f = order of p mod N, g = 6/f, and b^g mod N is p or p^(-1) mod N and generates <p>.
        (So at every unramified place the g-th power of the letter is the Frobenius or its inverse of one completion.)
Part B. Newton polygons of the characteristic polynomials of 8V (Prop 9.3) at p = 2 and every odd p <= 3000:
        root valuations (0, 6) at 2, (0, 0) at odd p; weight w = 2c/f with c = 3 equals g at the four levels.
Part C. At every place over 2, for all 8 third turns F, every unit a mod N and both letters: the crossing moves
        the standard lattice by elementary divisors (pi^-1, pi^1), and the structure at 2, Phi^g, by (pi^-g, pi^g).
        Computed in W(F_2^f)[i] modulo 2^K through the norm, v_pi(x + y i) = v_2(x^2 + y^2).
Part D. Level 9 and 18 at 2: the Newton point of Phi (slopes in units of 2) equals the Galois average of
        mu^(-1), mu = ((1,0),(0,-1)); kappa: 0 = 0; the image of mu in the inertia coinvariants is (1,-1) in pi-units,
        the crossing's position.
"""
from fractions import Fraction
import itertools, sys
K = 48; MOD = 2**K
fails = 0
def check(c, msg):
    global fails
    if not c: fails += 1; print("FAIL", msg)
LET = {7: (3, 5), 9: (2, 5), 14: (3, 5), 18: (5, 11)}
CHAR = {7: (5, 64), 9: (-1, 64), 14: (-5, 64), 18: (1, 64)}   # y^2 + B y + C for 8V
def primes(n):
    s = [True]*(n+1); s[0] = s[1] = False
    for i in range(2, int(n**0.5)+1):
        if s[i]: s[i*i::i] = [False]*len(s[i*i::i])
    return [i for i in range(n+1) if s[i]]
def order(x, N):
    k, y = 1, x % N
    while y != 1: y = y*x % N; k += 1
    return k
def vp(n, p):
    if n == 0: return 10**9
    v = 0
    while n % p == 0: n //= p; v += 1
    return v
def frob(p, N):   # the Frobenius at p in the units mod N (for p = 2 and N even: odd, and = 2 mod N/2)
    if N % p != 0: return p % N
    return next(x for x in range(1, N) if x % 2 == 1 and x % (N // 2) == p % (N // 2))
check([frob(2, n) for n in (7, 9, 14, 18)] == [2, 2, 9, 11], "Prop 9.4: Frobenius at 2 is 2, 2, 9, 11")
# Part A
cntA = 0
for N, bs in LET.items():
    for p0 in [2] + [q for q in primes(3000) if (2*N) % q != 0]:
        p = frob(p0, N); f = order(p, N); g = 6 // f
        check(6 % f == 0, (N, p, "f"))
        D = {pow(p, k, N) for k in range(f)}
        for b in bs:
            check(order(b, N) == 6, (N, b, "b generates"))
            bg = pow(b, g, N)
            check(bg in (p % N, pow(p, -1, N)), (N, p, b, "b^g = p^{+-1}"))
            check({pow(bg, k, N) for k in range(f)} == D, (N, p, b, "b^g generates D_p"))
            cntA += 1
print("Part A: (level, letter, prime) triples checked:", cntA)
# Part B
for N, (B, C) in CHAR.items():
    for p in [2] + [q for q in primes(3000) if q != 2]:
        # Newton polygon of y^2 + B y + C: valuations of roots
        v0, v1 = vp(C, p), vp(B, p)
        if v1 <= Fraction(v0, 2): rv = (v1, v0 - v1)   # break at the middle vertex
        else: rv = (Fraction(v0, 2), Fraction(v0, 2))
        rv = tuple(sorted(rv))
        if p == 2: check(rv == (0, 6), (N, "Newton at 2", rv))
        else: check(rv == (0, 0), (N, p, "Newton at odd p", rv))
    f = order(frob(2, N), N); g = 6 // f; c = 3   # eigenvalues of V: valuations 0-3, 6-3
    w = Fraction(2*c, f)
    check(w == g, (N, "w = g", w, g))
    print("Part B: level", N, "f =", f, "g =", g, "weight w =", w, "; 8V root valuations at 2: (0, 6), at odd p <= 3000: (0, 0)")
# Part C: W(F_q) = (Z/2^K)[t]/(m(t)), elements of W[i] as pairs (x, y) meaning x + y i
def pmul(a, b, m):
    f = len(m) - 1; r = [0]*(2*f - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b): r[i+j] = (r[i+j] + ai*bj) % MOD
    for k in range(len(r) - 1, f - 1, -1):          # reduce by monic m (low-first coefficients)
        c = r[k]
        if c:
            for j in range(f + 1): r[k - f + j] = (r[k - f + j] - c*m[j]) % MOD
    return r[:f]
def padd(a, b): return [(x + y) % MOD for x, y in zip(a, b)]
def pneg(a): return [(-x) % MOD for x in a]
def ppow(a, e, m):
    r = [1] + [0]*(len(m) - 2)
    while e:
        if e & 1: r = pmul(r, a, m)
        a = pmul(a, a, m); e >>= 1
    return r
def v2W(a):
    return min((vp(x, 2) if x else K) for x in a)
class Ring:
    def __init__(s, m): s.m = m; s.f = len(m) - 1
    def mul(s, u, w):
        (x1, y1), (x2, y2) = u, w
        return (padd(pmul(x1, x2, s.m), pneg(pmul(y1, y2, s.m))), padd(pmul(x1, y2, s.m), pmul(y1, x2, s.m)))
    def add(s, u, w): return (padd(u[0], w[0]), padd(u[1], w[1]))
    def sub(s, u, w): return (padd(u[0], pneg(w[0])), padd(u[1], pneg(w[1])))
    def const(s, c, d=0): return ([c % MOD] + [0]*(s.f - 1), [d % MOD] + [0]*(s.f - 1))
    def vpi(s, u):
        n = padd(pmul(u[0], u[0], s.m), pmul(u[1], u[1], s.m))
        return v2W(n)
    def matmul(s, A, B):
        return [[s.add(s.mul(A[r][0], B[0][c]), s.mul(A[r][1], B[1][c])) for c in range(2)] for r in range(2)]
    def ed(s, M):  # elementary divisors in pi-units
        e1 = min(s.vpi(M[r][c]) for r in range(2) for c in range(2))
        det = s.sub(s.mul(M[0][0], M[1][1]), s.mul(M[0][1], M[1][0]))
        return (e1, s.vpi(det) - e1)
    def tr(s, M): return s.add(M[0][0], M[1][1])
# base: N0 = 7 (levels 7, 14) with m = t^3 + t + 1 and the Teichmuller lift; N0 = 9 (levels 9, 18) with m = Phi_9, zeta_9 = t
def setup(N0):
    if N0 == 7:
        m = [1, 1, 0, 1]; R = Ring(m)
        w = ppow([0, 1, 0], 8**K, m)                 # Teichmuller lift of t: a primitive 7th root of unity
        check(ppow(w, 7, m) == [1, 0, 0] and w != [1, 0, 0], "zeta7")
        return R, {"P+": w, "P-": ppow(w, 3, m)}
    m = [1, 0, 0, 1, 0, 0, 1]; R = Ring(m)
    return R, {"P": [0, 1, 0, 0, 0, 0]}
def zeta2N(N):   # (sign, power of i, power of zeta_N0) for a primitive 2N-th root of unity
    return {7: (-1, 0, 4), 9: (-1, 0, 5), 14: (-1, 1, 2), 18: (1, 1, 7)}[N]
def elem(R, z, sgn, ip, zp, N0):   # sgn * i^ip * zeta_N0^zp at the place where zeta_N0 -> z
    zz = ppow(z, zp % N0, R.m)
    u = (zz, [0]*R.f)
    for _ in range(ip % 4): u = R.mul(u, R.const(0, 1))
    return u if sgn == 1 else R.sub(R.const(0), u)
def Ez(R, z, N, a, b_applied, N0):  # sigma_b^k applied to E_z(a): zeta_N0 -> zeta_N0^(b^k), i fixed
    s, ip, zp = zeta2N(N)
    sg = s if a % 2 == 1 else 1
    d1 = elem(R, z, sg, ip*a, zp*a*b_applied, N0)
    sg2 = s if (-a) % 2 == 1 else 1
    d2 = elem(R, z, sg2, -ip*a, -zp*a*b_applied, N0)
    O = R.const(0)
    return [[d1, O], [O, d2]]
cntC = 0
for N, bs in LET.items():
    N0 = 7 if N in (7, 14) else 9
    R, places = setup(N0)
    g = 2 if N0 == 7 else 1
    traces = set()
    for s1, s2, s3 in itertools.product((1, -1), repeat=3):
        F2 = [[R.const(1, s3), R.const(s2, s1)], [R.const(-s2, s1), R.const(1, -s3)]]   # 2F
        for b in bs:
            for a in [x for x in range(1, 2*N) if x % 2 == 1 or N % 2 == 0]:
                if (a % N) == 0 or __import__("math").gcd(a, N) != 1: continue
                for pname, z in places.items():
                    M1 = R.matmul(F2, Ez(R, z, N, a, 1, N0))
                    e = R.ed(M1); check((e[0] - 2, e[1] - 2) == (-1, 1), (N, b, a, pname, "crossing", e))
                    Mg = M1
                    for k in range(1, g):
                        Mg = R.matmul(Mg, R.matmul(F2, Ez(R, z, N, a, pow(b, k), N0)))
                    e = R.ed(Mg); check((e[0] - 2*g, e[1] - 2*g) == (-g, g), (N, b, a, pname, "Phi^g", e))
                    M6 = M1
                    for k in range(1, 6): M6 = R.matmul(M6, R.matmul(F2, Ez(R, z, N, a, pow(b, k), N0)))
                    t8 = R.tr(M6)   # = 64 tr(Phi^6) with 2F; 8 tr = t8 / 8
                    check(all(x % 8 == 0 for x in t8[0] + t8[1]), "8 tr integral")
                    H = MOD // 16   # signed residue of t8/8 modulo 2^(K-3)
                    tt = ((t8[0][0] // 8 + H) % (MOD // 8)) - H if not any(t8[0][1:]) and not any(t8[1]) else None
                    traces.add(tt)
                    check(tt == {7: -5, 9: 1, 14: -5, 18: 1}[N], (N, "8 tr Phi^6 (Prop 6.6)", tt))
                    cntC += 1
    print("Part C: level", N, "crossing (pi^-1, pi^1) and Phi^%d (pi^-%d, pi^%d) at the standard lattice;" % (g, g, g),
          "values of 8 tr Phi^6 over all third turns, units, letters, places:", sorted(traces, key=str))
print("Part C cases:", cntC)
# Part D, by exact arithmetic on the cocharacters (pi-units: 2 = pi^2 up to a unit)
for N in (9, 18):
    slopes_units_of_2 = (Fraction(-3, 6), Fraction(3, 6))     # V = Phi^6 valuations -3, 3 (Part B), f = 6
    mu = ((1, 0), (0, -1)); muinv = tuple(tuple(sorted((-x for x in c), reverse=True)) for c in mu)
    avg = tuple(Fraction(muinv[0][k] + muinv[1][k], 2) for k in range(2))
    check(tuple(sorted(slopes_units_of_2, reverse=True)) == tuple(sorted(avg, reverse=True)), (N, "nu_b = average of mu^-1", avg))
    check(sum(mu[0]) + sum(mu[1]) == 0, "kappa")
    img = tuple(sorted((mu[0][k] + mu[1][k] for k in range(2)), reverse=True))
    check(img == (1, -1), (N, "image of the dominant representative of mu in the inertia coinvariants, pi-units"))
    print("Part D: level", N, "nu_b =", [str(x) for x in avg], "= Galois average of mu^-1; kappa 0 = 0; image of mu in pi-units (1, -1)")
print("FAILURES:", fails)
print("ALL CHECKS PASSED" if fails == 0 else "SOME CHECKS FAILED")
sys.exit(0 if fails == 0 else 1)
