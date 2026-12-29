"""28 December 2026. At the four pairs, in exact arithmetic in Q(i)(zeta_N)[w]/(w^2 - D), the involution J carries one
of the two twists with a leg and its conjugate to the other. The class W and the projector e+ are built here as in
section_13_11_the_two_orientations_and_their_mixtures_at_the_four_pairs.
For Xpp(mu) = (c(mu) e+ + mu^-1 e-) Y and Xs(mu) = (mu e+ + c(mu)^-1 e-) Y, with J = [[0,1],[-1,0]], the program checks:
  (a) Xs = (mu/c(mu)) * Xpp;   (b) c(Xpp) = J Xs J^-1 (entrywise conjugate);   (c) J* J = 1;
  (d) the integer facts of Proposition 13.11.17f, by direct enumeration.

Statement of the paper: Corollary 13.11.17j, and the integer facts of Proposition 13.11.17f.
"""
import sys
sys.path.insert(0, sys.argv[1])
from math import gcd
from fractions import Fraction as Fr
from section_13_11_library_the_field_q_i_zeta_n_in_exact_arithmetic import K, G0, G1, GI
class W:
    def __init__(s, F, D): s.F, s.D = F, F.const((Fr(D), Fr(0)))
    def el(s, a, b=None): return (a, b if b is not None else s.F.zero())
    def add(s, x, y): return (s.F.add(x[0], y[0]), s.F.add(x[1], y[1]))
    def sub(s, x, y): return (s.F.sub(x[0], y[0]), s.F.sub(x[1], y[1]))
    def mul(s, x, y):
        F = s.F
        return (F.add(F.mul(x[0], y[0]), F.mul(s.D, F.mul(x[1], y[1]))), F.add(F.mul(x[0], y[1]), F.mul(x[1], y[0])))
    def conj(s, x): return (s.F.conj(x[0]), s.F.conj(x[1]))
    def sig(s, x, e): return (s.F.sig(x[0], e), s.F.sig(x[1], e))
    def inv(s, x):
        F = s.F; n = F.sub(F.mul(x[0], x[0]), F.mul(s.D, F.mul(x[1], x[1]))); ni = F.inv(n)
        return (F.mul(x[0], ni), F.neg(F.mul(x[1], ni)))
def M(R, A, B): return [[R.add(R.mul(A[r][0], B[0][c]), R.mul(A[r][1], B[1][c])) for c in range(2)] for r in range(2)]
def eq(A, B): return all(A[r][c] == B[r][c] for r in range(2) for c in range(2))
bad = good = 0
for N, b in [(7, 3), (7, 5), (9, 2), (9, 5)]:
    t = {7: -5, 9: 1}[N]; F = K(N); R = W(F, t*t - 256)
    c0 = lambda g: R.el(F.const(g)); one, zero = c0(G1), c0(G0); I_ = c0(GI); w = R.el(F.zero(), F.const(G1))
    pi = R.add(one, I_); sg = lambda x: R.sig(x, b)
    def z2N(m):
        m %= 2*N; z = F.mono((m*(N + 1)//2) % N); return R.el(z if m % 2 == 0 else F.neg(z))
    h = Fr(1, 2); turns = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            for s3 in (1, -1):
                for s4 in (1, -1):
                    p, q = c0((s1*h, s2*h)), c0((s3*h, s4*h)); turns.append([[p, q], [R.sub(zero, R.conj(q)), R.conj(p)]])
    zN = R.el(F.mono(1))
    mus = [R.mul(I_, R.inv(pi)), R.sub(one, R.mul(zN, R.inv(pi))), R.add(c0((Fr(2), Fr(0))), zN), R.add(one, R.mul(w, I_))]
    J = [[zero, one], [R.sub(zero, one), zero]]; Ji = [[zero, R.sub(zero, one)], [one, zero]]
    Jst = [[R.conj(J[c][r]) for c in range(2)] for r in range(2)]
    ok = eq(M(R, Jst, J), [[one, zero], [zero, one]]); good += ok; bad += (not ok)
    for Fm in turns:
        for m in [m for m in range(1, N) if gcd(m, N) == 1]:
            Y = M(R, Fm, [[z2N(-m), zero], [zero, z2N(m)]])
            V, cur = Y, Y
            for _ in range(5):
                cur = [[sg(x) for x in row] for row in cur]; V = M(R, V, cur)
            ly = R.mul(R.add(c0((Fr(t), Fr(0))), w), c0((Fr(1, 16), Fr(0)))); lx = R.mul(R.sub(c0((Fr(t), Fr(0))), w), c0((Fr(1, 16), Fr(0))))
            i12 = R.inv(V[0][1]); x, y = R.mul(R.sub(lx, V[0][0]), i12), R.mul(R.sub(ly, V[0][0]), i12); d = R.inv(R.sub(y, x))
            ep = [[R.sub(zero, R.mul(x, d)), d], [R.sub(zero, R.mul(R.mul(x, y), d)), R.mul(y, d)]]
            em = [[R.sub(one, ep[0][0]), R.sub(zero, ep[0][1])], [R.sub(zero, ep[1][0]), R.sub(one, ep[1][1])]]
            comb = lambda a1, a2: [[R.add(R.mul(a1, ep[r][s]), R.mul(a2, em[r][s])) for s in range(2)] for r in range(2)]
            for mu in mus:
                mc, mi = R.conj(mu), R.inv(mu)
                Xpp, Xs = M(R, comb(mc, mi), Y), M(R, comb(mu, R.inv(mc)), Y)
                q = R.mul(mu, R.inv(mc))
                a = eq(Xs, [[R.mul(q, e) for e in row] for row in Xpp])
                bb = eq([[R.conj(e) for e in row] for row in Xpp], M(R, M(R, J, Xs), Ji))
                good += a + bb; bad += (not a) + (not bb)
    print("pair", (N, b), "done", flush=True)
# (d) integer facts
def pw(b, k, N): return pow(b, k, N) if k >= 0 else pow(pow(b, -1, N), -k, N)
for N, b in [(7, 3), (7, 5), (9, 2), (9, 5)]:
    print((N, b), "b^3 mod N =", pow(b, 3, N), "| least |k| with b^k = 2:", min([k for k in range(-12, 13) if k and pw(b, k, N) == 2], key=abs),
          "| 2^k = -1 for k in", [k for k in range(1, 7) if pow(2, k, N) == N - 1])
print("checks held", good, "failed", bad)
