#!/usr/bin/env python3
"""27 December 2026. Exact arithmetic only (integers modulo 2^48 and polynomials over F_2).

Pinned, in words.
A. The two counts to level 99. For every odd N from 3 to 99 and every letter b modulo N of which 2 is a power,
   n is the order of b, f the order of 2, the degrees are the class k0 + nZ, d is the least absolute value of
   a degree and o = n/f is the number of places over 2 in an orbit of the letter. Then f divides n, o divides
   every degree, d = o at 167 of the 767 pairs and at 79 of the 437 pairs in which b generates the units,
   k and -k are both degrees only for N = 3, and the first level at which d differs from o is 11, with the
   letters 7 and 8, where d = 3 and o = 1.
B. Theorem 13.7.14 at the levels 5, 7, 9, 11, 13, 15, 17 and 21, in Z[w]/(Phi_4N), w = zeta_4N, i = w^N, s = w^2,
   pi = 1 + i, for every letter with a degree, the sixteen third turns at level 11 and four elsewhere, and
   the momenta 1 and 2 (and 3 where 3 divides N). With A = pi F E_s(m) and sigma: w -> w^t, t = r mod 2N,
   t = 1 mod 4: the product A sigma(A) ... sigma^(j-1)(A) = pi^j Q_j has determinant pi^(2j); modulo pi it is
   c_j (1,1)^T (sigma^(j-1) s^-m, sigma^(j-1) s^m) with c_j the product of sigma^i(s^-m + s^m), i <= j-2; it
   is nonzero at every place over 2 (so Phi^j moves the standard lattice by exactly j coroots); for j = n the
   trace is a unit at every place (so the step has the eigenvalues pi^-n and pi^n times units); the same
   non-vanishing holds for the inverse twist with A' = sigma^-1(adj A); and sigma^k = sigma_2 for the degree k.
"""
import sys, time
from math import gcd
MOD = 1 << 48
fails = 0; checks = 0
def ck(c, what):
    global fails, checks
    checks += 1
    if not c: fails += 1; print("FAIL:", what)
def order(a, N):
    k, x = 1, a % N
    while x != 1: x = x * a % N; k += 1
    return k
def degree(b, N):                                           # (n, k0): k0 the least k >= 1 with b^k = 2, or None
    n = order(b, N); x = 1
    for k in range(1, n + 1):
        x = x * b % N
        if x == 2 % N: return n, k
    return None
def phi(N): return sum(1 for a in range(1, N) if gcd(a, N) == 1)
def cyclo(n, _c={}):                                        # Phi_n, low degree first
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
class Ring:                                                 # Z[w]/(Phi_4N) modulo 2^48
    def __init__(s, N):
        s.N = N; P = cyclo(4 * N); s.n = n = len(P) - 1; s.red = []; v = [1] + [0] * (n - 1)
        for e in range(4 * N):
            s.red.append(v); top = v[-1]; v = [0] + v[:-1]
            if top: v = [(x - top * P[j]) % MOD for j, x in enumerate(v)]
    def w(s, e): return s.red[e % (4 * s.N)][:]
    def sub(s, a, b): return [(x - y) % MOD for x, y in zip(a, b)]
    def add(s, a, b): return [(x + y) % MOD for x, y in zip(a, b)]
    def scal(s, k, a): return [k * x % MOD for x in a]
    def mul(s, a, b):
        n = s.n; pr = [0] * (2 * n - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b): pr[i + j] += x * y
        out = pr[:n]
        for e in range(n, 2 * n - 1):
            if pr[e]:
                for q, z in enumerate(s.red[e]):
                    if z: out[q] += pr[e] * z
        return [x % MOD for x in out]
    def sig(s, a, t):
        out = [0] * s.n
        for e, x in enumerate(a):
            if x:
                for q, z in enumerate(s.red[e * t % (4 * s.N)]):
                    if z: out[q] += x * z
        return [x % MOD for x in out]
def mm(R, A, B): return [[R.add(R.mul(A[i][0], B[0][j]), R.mul(A[i][1], B[1][j])) for j in (0, 1)] for i in (0, 1)]
def ms(R, A, t): return [[R.sig(x, t) for x in row] for row in A]
def det(R, A): return R.sub(R.mul(A[0][0], A[1][1]), R.mul(A[0][1], A[1][0]))
def adj(R, A): z = [0] * R.n; return [[A[1][1], R.sub(z, A[0][1])], [R.sub(z, A[1][0]), A[0][0]]]
def pmod(a, b):                                             # polynomials over F_2 as bit masks
    db = b.bit_length()
    while a.bit_length() >= db: a ^= b << (a.bit_length() - db)
    return a
def pgcd(a, b):
    while b: a, b = b, pmod(a, b)
    return a
def pmul(a, b, P):
    out = 0
    while b:
        if b & 1: out ^= a
        a <<= 1; b >>= 1
    return pmod(out, P)

t0 = time.time()
tot = agree = gens = gagree = 0; first = None                # part A
for N in range(3, 100, 2):
    f = order(2, N)
    for b in range(2, N):
        dg = degree(b, N) if gcd(b, N) == 1 else None
        if not dg: continue
        n, k0 = dg; d = min(k0, n - k0); ck(n % f == 0, "f divides n"); o = n // f
        ck(k0 % o == 0 and n % o == 0, "o divides every degree"); ck((2 * k0 == n) == (N == 3), "k and -k both degrees only at 3")
        tot += 1; agree += d == o; ck(d % o == 0 and d >= o, "d is a multiple of o")
        if n == phi(N): gens += 1; gagree += d == o
        if d != o and first is None: first = N
        if N == first and d != o: print(f"A. first level with d != o: N = {N}, letter {b}: n = {n}, f = {f}, least positive degree {k0}, d = {d}, o = {o}")
print(f"A. pairs {tot}, d = o at {agree}, differ at {tot - agree}; generators {gens}, of which d = o at {gagree}")
ck((tot, agree, gens, gagree, first) == (767, 167, 437, 79, 11), "the counts 767, 167, 437, 79 and the first level 11")
ALL16 = [(a, b, c, d) for a in (1, -1) for b in (1, -1) for c in (1, -1) for d in (1, -1)]
for N in (5, 7, 9, 11, 13, 15, 17, 21):                      # part B
    R = Ring(N); P = sum((c & 1) << e for e, c in enumerate(cyclo(N))); v = pow(4, -1, N); I = R.w(N); ncase = 0
    one = R.w(0); t2 = next(u for u in range(1, 4 * N, 4) if (u - N - 2) % (2 * N) == 0)
    def bits(a):                                            # reduction modulo pi: w -> x^v in F_2[x]/Phi_N
        p = 0
        for e, x in enumerate(a):
            if x & 1: p ^= 1 << (v * e % N)
        return pmod(p, P)
    def allplaces(M): return pgcd(pgcd(pgcd(pgcd(P, bits(M[0][0])), bits(M[0][1])), bits(M[1][0])), bits(M[1][1])) == 1
    def g(x, y): return R.add(R.scal((x - y) // 2, one), R.scal((x + y) // 2, I))      # (1 + i)(x + y i)/2
    for b in range(2, N):
        dg = degree(b, N) if gcd(b, N) == 1 else None
        if not dg: continue
        n, k0 = dg; ks = k0 if 2 * k0 <= n else k0 - n; r = b if b % 2 else b + N
        t = next(u for u in range(1, 4 * N, 4) if (u - r) % (2 * N) == 0); ti = pow(t, -1, 4 * N)
        ck(pow(t, ks, 4 * N) == t2 and pow(t, k0, 4 * N) == t2 and R.sig(I, t) == I, "sigma^k = sigma_2 for the degrees, i fixed")
        for e in (ALL16 if N == 11 else ALL16[::5]):
            pF = [[g(e[0], e[1]), g(e[2], e[3])], [g(-e[2], e[3]), g(e[0], -e[1])]]
            for m in (1, 2, 3) if N % 3 == 0 else (1, 2):
                A = [[R.mul(pF[i][0], R.w(-2 * m)), R.mul(pF[i][1], R.w(2 * m))] for i in (0, 1)]; ncase += 1
                cur, sA, ex, c = A, A, 2 * v * m % N, 1
                for j in range(1, n + 1):
                    if j > 1:
                        ei = ex * pow(r, j - 2, N) % N; c = pmul(c, pmod((1 << ei) ^ (1 << (N - ei)), P), P)
                        sA = ms(R, sA, t); cur = mm(R, cur, sA)
                    if j in (k0, abs(ks), n):
                        el = ex * pow(r, j - 1, N) % N; row = [pmul(c, pmod(1 << (N - el), P), P), pmul(c, pmod(1 << el, P), P)]
                        ck(det(R, cur) == R.scal(2 ** j, R.w(N * j)), "det of pi^j Q_j is pi^(2j)")
                        ck([[bits(x) for x in rw] for rw in cur] == [row, row], "reduction of pi^j Q_j is c_j (1,1)^T (row)")
                        ck(allplaces(cur), "pi^j Q_j is nonzero modulo pi at every place")
                ck(pgcd(P, bits(R.add(cur[0][0], cur[1][1]))) == 1, "the trace of pi^n V is a unit at every place")
                Ai = ms(R, adj(R, A), ti); cur, sA = Ai, Ai
                for j in range(2, abs(ks) + 1): sA = ms(R, sA, ti); cur = mm(R, cur, sA)
                ck(allplaces(cur) and det(R, cur) == R.scal(2 ** abs(ks), R.w(N * abs(ks))), "inverse twist: exact displacement")
        if N == 11: print(f"B. level 11, letter {b}: r = {r}, order {n}, degrees {k0} + {n}Z, least absolute value {ks:+d}")
    print(f"B. level {N}: {ncase} cases, {checks} checks so far, {fails} failures, {time.time() - t0:.0f} s"); sys.stdout.flush()
print("ALL CHECKS HOLD" if not fails else f"{fails} FAILURES"); sys.exit(1 if fails else 0)
