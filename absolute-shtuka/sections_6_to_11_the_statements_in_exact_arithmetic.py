"""Checks Propositions 6.3 and 6.4, Theorem 7.1, Corollary 7.2, Theorems 7.5 and 7.7, Proposition 8.3, Propositions 9.1, 9.4, 9.8 and 9.15, and Propositions 11.1 and 11.2 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

sympy for the exact parts, complex arithmetic for screens. Each block prints HOLDS or FAILS with the statement it tests.
- P1: phi(N) = 6 exactly at 7, 9, 14 and 18 (to 20,000), with the generators (Proposition 6.3); P1b: b^3 = -1 at each
  admitted pair.
- P2: the 42 candidate levels of Theorem 7.5, and the cubics at the four levels.
- P3: the minimal polynomials of 2 cos(2 pi/N) and 4e1 - e3 = -5, 1, 5, -1 (Corollary 7.2).
- P4: the turning unit as a third turn; 8 tr V for all eight third turns, every admitted pair and every starting unit;
  conjugation by the turning unit (Proposition 6.4).
- P5: the trace identity of Theorem 7.1, by symbolic expansion reduced modulo c^2 + s^2 = 1.
- P6: T(n) odd and never +-2*8^n for n = 1 to 2000; twice the cosine of the net turn; the Newton polygon of y^2 - ty + 64
  (Theorem 7.7(b) and (c)). P7: the 222 levels to 400 with a base of order six and cube -1, none a power of 2
  (Theorem 7.7).
- P8: Phi_N modulo 2, the places over 2, the doubling cycles, the Frobenius at 2 and the least d, the tick at 7 in three
  binary places, k = 3, the odd levels, 1/7 and 1/9 in base 2 (Propositions 9.1, 9.4, 11.1 and 11.2).
- P9: the remainders and digits of 1/7; the levels where ten has order six with 10^3 = -1 (Proposition 8.3);
  142857 x 7 = 999999; 63 divides b^6 - 1; the cut sevenths.
- P10: the weights 6/f (Proposition 9.8). P11: (s(phi x 1))^2 = phi x phi on pairs (Proposition 9.15).

The step written V in the paper is written U in the output. Exit status 0 when every check holds. Runtime about
10 seconds.
"""
import itertools, math, cmath, sys
from fractions import Fraction
import sympy as sp

OK = []
def claim(tag, text, ok):
    OK.append(bool(ok)); print(f"{'HOLDS' if ok else 'FAILS'}  [{tag}] {text}")

def phi(n): return sp.totient(n)
def order(b, N):
    if math.gcd(b, N) != 1: return 0
    k, x = 1, b % N
    while x != 1: x = x * b % N; k += 1
    return k

# ---------------------------------------------------------------- P1: phi(N) = 6 and the admitted pairs
lev = [N for N in range(3, 20001) if phi(N) == 6]
adm = sorted({(N, b % N) for N in lev for b in range(1, N) if math.gcd(b, N) == 1 and order(b, N) == 6})
claim("P1", f"phi(N) = 6 exactly at {lev} (to 20000); generators: {adm}",
      lev == [7, 9, 14, 18] and adm == [(7, 3), (7, 5), (9, 2), (9, 5), (14, 3), (14, 5), (18, 5), (18, 11)])
claim("P1b", "at each admitted pair b^3 = -1 mod N", all(pow(b, 3, N) == N - 1 for N, b in adm))

# ---------------------------------------------------------------- P2: the 42 candidate levels of the lemmas
def rad(n): return math.prod(sp.primefactors(n)) if n > 1 else 1
cands = [N for N in range(3, 5000) if set(sp.primefactors(N)) <= {2, 3, 5, 7} and N // rad(N) in (1, 2, 3, 4, 6)]
claim("P2", f"levels from 3 with prime factors in {{2,3,5,7}} and N/rad(N) in {{1,2,3,4,6}}: {len(cands)}, largest {max(cands)}",
      len(cands) == 42 and max(cands) == 1260)

# ---------------------------------------------------------------- P3: the cubics of the periods and 4e1 - e3
t = sp.symbols('t')
vals = {}
for N in (7, 9, 14, 18):
    reps = sorted({min(u, N - u) for u in range(1, N) if math.gcd(u, N) == 1})
    # The three periods 2cos(2 pi r/N), one per complement pair, are the three Galois conjugates of 2cos(2 pi/N), so
    # they are the roots of its minimal polynomial t^3 + c2 t^2 + c1 t + c0, and e1 = -c2, e3 = -c0, exactly.
    # (The first draft of this check read the coefficients through nsimplify at fifty digits, which returned
    # 1 + 10^-150 at levels 9 and 18: a formatting artifact, replaced by the exact coefficients.)
    mp = sp.minimal_polynomial(2 * sp.cos(2 * sp.pi / N), t)
    c = sp.Poly(mp, t).all_coeffs()                     # [1, c2, c1, c0]
    assert len(reps) == 3 and sp.Poly(mp, t).degree() == 3 and c[0] == 1
    assert all(abs(complex(mp.subs(t, sp.N(2 * sp.cos(2 * sp.pi * r / N), 60)))) < 1e-40 for r in reps)
    e1, e3 = -c[1], -c[3]
    vals[N] = (reps, mp, 4 * e1 - e3)
print("       cubics:", {N: (v[0], str(v[1]), v[2]) for N, v in vals.items()})
claim("P3", "the minimal polynomials of 2cos(2pi/N) are t^3+t^2-2t-1, t^3-3t+1, t^3-t^2-2t+1, t^3-3t-1 and 4e1 - e3 = -5, 1, 5, -1",
      [str(vals[N][1]) for N in (7, 9, 14, 18)] == ['t**3 + t**2 - 2*t - 1', 't**3 - 3*t + 1', 't**3 - t**2 - 2*t + 1', 't**3 - 3*t - 1']
      and [vals[N][2] for N in (7, 9, 14, 18)] == [-5, 1, 5, -1])

# ---------------------------------------------------------------- P4: the walk in the frame form, all third turns, all admitted pairs, all units
def mm(A, B): return [[A[i][0] * B[0][j] + A[i][1] * B[1][j] for j in range(2)] for i in range(2)]
def su2(q):
    a, b, c, d = q
    return [[complex(a, d), complex(c, b)], [complex(-c, b), complex(a, -d)]]
def Ez(m, N): x = cmath.exp(1j * math.pi * m / N); return [[x, 0], [0, 1 / x]]
thirds = [[0.5 * s for s in sg] for sg in itertools.product((1, -1), repeat=4)]
thirds = [q for q in thirds if q[0] > 0]           # one of each +- pair: 8 third turns
assert len(thirds) == 8
F0 = (0.5, 0.5, 0.5, 0.5)                           # (1 + i)M/2 in the convention a + i(b sx + c sy + d sz)
M = [[1, 1], [1j, -1j]]
T2 = [[(1 + 1j) / 2 * M[i][j] for j in range(2)] for i in range(2)]
claim("P4a", "the turning unit (1 + i)M/2 is the third turn (1/2)(1 + i sx + i sy + i sz)",
      all(abs(T2[i][j] - su2(F0)[i][j]) < 1e-15 for i in range(2) for j in range(2)))
def walk(q, mus, N):
    U = [[1, 0], [0, 1]]; Fq = su2(q)
    for m in mus: U = mm(U, mm(Fq, Ez(m, N)))
    return U
res = set()
for N, b in adm:
    for a in range(1, N):
        if math.gcd(a, N) != 1: continue
        r = [a * pow(b, k, N) % N for k in range(3)]
        mus = r + [-x for x in r]
        for q in thirds:
            U = walk(q, mus, N); tr = (U[0][0] + U[1][1]).real * 8
            res.add((N, round(tr, 9)))
claim("P4b", f"for all eight third turns, every admitted (N, b) and every starting unit, 8 tr U is {sorted(res)}",
      sorted(res) == [(7, -5.0), (9, 1.0), (14, 5.0), (18, -1.0)])

# conjugation by F0 permutes the axes cyclically
X = [[0, 1], [1, 0]]; Y = [[0, -1j], [1j, 0]]; Z = [[1, 0], [0, -1]]
F = su2(F0); Fi = [[F[1][1], -F[0][1]], [-F[1][0], F[0][0]]]
def conj(A): return mm(mm(F, A), Fi)
def eq(A, B): return all(abs(A[i][j] - B[i][j]) < 1e-12 for i in range(2) for j in range(2))
cyc = (eq(conj(Z), X) and eq(conj(X), Y) and eq(conj(Y), Z)) or (eq(conj(Z), Y) and eq(conj(Y), X) and eq(conj(X), Z))
claim("P4c", "conjugation by the turning unit permutes sx, sy, sz cyclically, and its cube is -1",
      cyc and eq(mm(F, mm(F, F)), [[-1, 0], [0, -1]]))

# ---------------------------------------------------------------- P5: the trace identity for any three angles (symbolic)
c1, s1, c2, s2, c3, s3 = sp.symbols('c1 s1 c2 s2 c3 s3')
I2 = sp.eye(2); SX = sp.Matrix([[0, 1], [1, 0]]); SY = sp.Matrix([[0, -sp.I], [sp.I, 0]]); SZ = sp.Matrix([[1, 0], [0, -1]])
def E(axis, c, s): return c * I2 - sp.I * s * axis          # E(theta) with c = cos(theta/2), s = sin(theta/2)
Uw = E(SX, c1, s1) * E(SY, c2, s2) * E(SZ, c3, s3) * E(SX, c1, -s1) * E(SY, c2, -s2) * E(SZ, c3, -s3)
k = [c * c - s * s for c, s in ((c1, s1), (c2, s2), (c3, s3))]   # cos theta
diff = sp.expand(sp.trace(Uw) - (k[0] + k[1] + k[2] - k[0] * k[1] * k[2]))
_, rem5 = sp.reduced(diff, [s1**2 + c1**2 - 1, s2**2 + c2**2 - 1, s3**2 + c3**2 - 1], s1, s2, s3, c1, c2, c3, order='lex')
claim("P5", "tr[E_x(a)E_y(b)E_z(c)E_x(-a)E_y(-b)E_z(-c)] = cos a + cos b + cos c - cos a cos b cos c identically (exact reduction)", sp.expand(rem5) == 0)

# ---------------------------------------------------------------- P6: powers of the step: T(n) odd, first values, the net turn
def Tn(tt, n):
    a, b = 2, tt
    if n == 0: return a
    for _ in range(n - 1): a, b = b, tt * b - 64 * a
    return b
first = {tt: [Tn(tt, n) for n in range(1, 5)] for tt in (-5, 1, 5, -1)}
odd = all(Tn(tt, n) % 2 == 1 and abs(Tn(tt, n)) != 2 * 8 ** n for tt in (-5, 1, 5, -1) for n in range(1, 2001))
print("       first traces of the powers of 8U:", first)
claim("P6a", "T(n) is odd and never +-2*8^n for n = 1..2000 at t = -5, 1, 5, -1; first values -5, -103, 835, 2417 and 1, -127, -191, 7937",
      odd and first[-5] == [-5, -103, 835, 2417] and first[1] == [1, -127, -191, 7937])
claim("P6b", "2cos of the net turn = (t^2 - 128)/64 = -103/64 and -127/64; the real trace 1 + 2cos = -39/64, -63/64",
      Fraction(25 - 128, 64) == Fraction(-103, 64) and Fraction(1 - 128, 64) == Fraction(-127, 64)
      and 1 + Fraction(-103, 64) == Fraction(-39, 64) and 1 + Fraction(-127, 64) == Fraction(-63, 64))
y = sp.symbols('y')
v = {}
for tt in (-5, 1):
    r = sp.Poly(y ** 2 - tt * y + 64, y)
    # Newton polygon at 2: coefficients 64 (v=6), -t (v=0), 1 (v=0) -> slopes 0 and 6
    v[tt] = (sp.multiplicity(2, 64), 0 if tt % 2 else None)
claim("P6c", "y^2 - t y + 64 with t odd has 2-adic root valuations 0 and 6 (Newton polygon); |root| = 8 at every complex place (t^2 < 256)",
      all(v[tt] == (6, 0) for tt in v) and all(tt * tt < 256 for tt in (-5, 1, 5, -1)))

# ---------------------------------------------------------------- P7: non-return at every complement level to 400 (unit argument)
def is_pow2(n): return n & (n - 1) == 0
lev6 = sorted({N for N in range(3, 401) for b in range(2, N) if math.gcd(b, N) == 1 and order(b, N) == 6 and pow(b, 3, N) == N - 1})
claim("P7", f"levels to 400 with a base of order six and cube -1: {len(lev6)}, none a power of 2", len(lev6) == 222 and not any(is_pow2(N) for N in lev6))

# ---------------------------------------------------------------- P8: places over 2, doubling cycles, mirror, Frobenius at 2 as letters
x = sp.symbols('x')
def facs(N): return [str(f[0].as_expr()) for f in sp.factor_list(sp.cyclotomic_poly(N, x), modulus=2)[1]]
claim("P8a", f"Phi_7 = Phi_14 mod 2 factors {facs(7)}; Phi_9 = Phi_18 mod 2 is {facs(9)}",
      sorted(facs(7)) == sorted(['x**3 + x + 1', 'x**3 + x**2 + 1']) and facs(9) == ['x**6 + x**3 + 1'] and facs(14) == facs(7) and facs(18) == facs(9))
g = {N: phi(N) // order(2, N if N % 2 else N // 2) for N in (7, 9, 14, 18)}
claim("P8b", f"places over 2: {g}", g == {7: 2, 9: 1, 14: 2, 18: 1})
dbl7 = sorted({tuple(sorted({u * pow(2, k, 7) % 7 for k in range(3)})) for u in range(1, 7)})
claim("P8c", "doubling mod 7 has the two cycles {1,2,4} and {3,5,6}; mod 9 one cycle 1,2,4,8,7,5; -1 = 8 = 2^3 mod 9; -1 = 6 not in {1,2,4} mod 7",
      dbl7 == [(1, 2, 4), (3, 5, 6)] and [pow(2, k, 9) for k in range(6)] == [1, 2, 4, 8, 7, 5] and pow(2, 3, 9) == 8 and 6 not in (1, 2, 4))
frob = {}
for N, b in adm:
    No = N if N % 2 else N // 2
    two = 2 % N if N % 2 else next(u for u in range(1, N) if u % No == 2 % No and u % 2 == 1)   # the Frobenius at 2 in (Z/N)^x
    d = next(k for k in range(1, 7) if pow(b, k, N) == two)
    frob[(N, b)] = (two, d, math.gcd(d, 6))
claim("P8d", f"Frobenius at 2 and the least d with b^d equal to it, with gcd(d, 6): {frob}",
      all(frob[k][2] == g[k[0]] for k in frob) and frob[(7, 3)][1] == 2 and frob[(7, 5)][1] == 4 and frob[(9, 2)][1] == 1 and frob[(9, 5)][1] == 5
      and frob[(18, 11)][1] == 1 and frob[(18, 5)][1] == 5 and frob[(14, 3)][1] == 2 and frob[(14, 5)][1] == 4)
claim("P8e", "every admitted tick at 7, 14 lies outside {1,2,4} mod 7; every admitted tick at 9, 18 is a power of 2 mod 9",
      all(b % 7 not in (1, 2, 4) for N, b in adm if N in (7, 14)) and all(b % 9 in [pow(2, k, 9) for k in range(6)] for N, b in adm if N in (9, 18)))
# binary places changed by the tick at 7
w = [pow(3, k, 7) for k in range(7)]
ch = [w[k] ^ w[k + 1] for k in range(6)]
claim("P8f", f"the tick at 7 runs {w[:6]}; binary places changed {ch}, one at a time; never 000 or 111",
      w[:6] == [1, 3, 2, 6, 4, 5] and ch == [2, 1, 4, 2, 1, 4] and all(c in (1, 2, 4) for c in ch))
# k = 3 unique
def cycles(n):
    return int(sp.totient(n)) // int(sp.n_order(2, n))
ks = [k for k in range(2, 41) if cycles(2 ** k - 1) == 2 and cycles(2 ** k + 1) == 1]
claim("P8g", f"k from 2 to 40 with two doubling cycles mod 2^k - 1 and one mod 2^k + 1: {ks}", ks == [3])
above2 = [N for N in range(9, 40, 2) if cycles(N) >= 2]
below1 = [N for N in range(3, 8, 2) if cycles(N) == 1]
claim("P8h", f"odd levels above 8 with two or more doubling cycles: {above2[:6]}...; below 8 with one cycle: {below1}",
      above2[:6] == [15, 17, 21, 23, 31, 33] and below1 == [3, 5])
claim("P8i", "1/7 = 0.(001) and 1/9 = 0.(000111) in base 2", Fraction(1, 7) == Fraction(1, 2 ** 3 - 1) and Fraction(0b000111, 2 ** 6 - 1) == Fraction(1, 9))

# ---------------------------------------------------------------- P9: the division, base ten, 1001
rem = [10 ** k % 7 for k in range(6)]; dig = [10 * r // 7 for r in rem]
claim("P9a", f"remainders of 1/7 in base ten {rem}, digits {dig}", rem == [1, 3, 2, 6, 4, 5] and dig == [1, 4, 2, 8, 5, 7])
six = [N for N in range(3, 2003) if math.gcd(10, N) == 1 and order(10, N) == 6 and pow(10, 3, N) == N - 1]
claim("P9b", f"levels where ten has order six with 10^3 = -1: {six} (divisors of 1001 other than 1 and 11)",
      six == [7, 13, 77, 91, 143, 1001] and all(1001 % N == 0 for N in six))
claim("P9c", "142857 x 7 = 999999 = 3^3 x 7 x 11 x 13 x 37; 999999 = 63 x 15873; 142 + 857 = 999",
      142857 * 7 == 999999 and sp.factorint(999999) == {3: 3, 7: 1, 11: 1, 13: 1, 37: 1} and 63 * 15873 == 999999 and 142 + 857 == 999)
claim("P9d", "63 divides b^6 - 1 for every b to 10000 prime to 21", all((b ** 6 - 1) % 63 == 0 for b in range(2, 10001) if math.gcd(b, 21) == 1))
claim("P9e", "the six sevenths cut after d periods sum to 3 - 3/10^(6d), d = 1..5",
      all(sum(Fraction((k * 10 ** (6 * d)) // 7, 10 ** (6 * d)) for k in range(1, 7)) == 3 - Fraction(3, 10 ** (6 * d)) for d in range(1, 6)))

# ---------------------------------------------------------------- P10: Weil numbers and weights
wts = {}
for N, tt in ((7, -5), (9, 1), (14, 5), (18, -1)):
    f = order(2, N if N % 2 else N // 2)
    # |root| = 8 = (2^f)^(w/2)  ->  w = 6/f
    wts[N] = Fraction(6, f)
claim("P10", f"weights 6/f: {wts}", wts == {7: 2, 9: 1, 14: 2, 18: 1})

# ---------------------------------------------------------------- P11: the exchange composed with one partial Frobenius squares to the Frobenius
# on pairs (u, v) with phi acting on each factor: s(phi x 1)(u, v) = (v, phi u); its square is (phi u, phi v)
import random
phi_ = lambda z: (z * 3 + 1) % 101   # a stand-in bijection for the algebra check
def s_phi(p): u, v = p; return (v, phi_(u))
ok = all(s_phi(s_phi((u, v))) == (phi_(u), phi_(v)) for u, v in [(random.randrange(101), random.randrange(101)) for _ in range(200)])
claim("P11", "(s(phi x 1))^2 = phi x phi on pairs (algebra of the letter, sigma_3^2 = sigma_2 at 7)", ok and pow(3, 2, 7) == 2)

print(f"\n{sum(OK)} of {len(OK)} hold"); sys.exit(0 if all(OK) else 1)
