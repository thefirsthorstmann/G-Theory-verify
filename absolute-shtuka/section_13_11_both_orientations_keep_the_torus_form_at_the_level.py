#!/usr/bin/env python3
"""section_13_11_both_orientations_keep_the_torus_form_at_the_level (28 December 2026): at the four pairs, in exact arithmetic in Q(i)(zeta_N)[w]/(w^2 - D),
D = t^2 - 256 with t = -5 at level 7 and 1 at level 9; the involution c is complex conjugation and fixes w; the
letter sigma_b fixes i and w.  With Y = F E_z(m), V = Y sigma(Y) ... sigma^5(Y), e+ the projector on the line of
eigenvalue (t + w)/16 of V along the other, and a parameter mu:
   Xpp(mu) = (c(mu) e+ + mu^-1 e-) Y      (Proposition 13.11.17 at the level: pole along mu on e-, zero along c(mu)),
   Xs(mu)  = (mu e+ + c(mu)^-1 e-) Y      (Proposition 13.11.17b at the level: the other orientation),
   X(mu)   = (mu e+ + mu^-1 e-) Y         (the lifted twist).
Checks: e+* = e- (Lemma 13.9.4(iii) at the level); Xpp* Xpp = 1 and Xs* Xs = 1 for every mu of the list;
det Xpp = c(mu)/mu, det Xs = mu/c(mu); X* X = 1 exactly for mu fixed by c; both orientations commute with e+
after the letter (the two lines are stable).  Cases: the first third turn with every unit m, every third turn with m = 1.

Statement of the paper: Proposition 13.11.17b, at the level.
"""
import sys
from math import gcd
from fractions import Fraction as Fr
from section_13_11_library_the_field_q_i_zeta_n_in_exact_arithmetic import K, G0, G1, GI

class W:
    """a + b w over the field F, w^2 = D rational, c and sigma fix w."""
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
        F = s.F
        n = F.sub(F.mul(x[0], x[0]), F.mul(s.D, F.mul(x[1], x[1])))
        ni = F.inv(n)
        return (F.mul(x[0], ni), F.neg(F.mul(x[1], ni)))

def M(R, A, B): return [[R.add(R.mul(A[r][0], B[0][c]), R.mul(A[r][1], B[1][c])) for c in range(2)] for r in range(2)]
def star(R, A): return [[R.conj(A[c][r]) for c in range(2)] for r in range(2)]
def det(R, A): return R.sub(R.mul(A[0][0], A[1][1]), R.mul(A[0][1], A[1][0]))
def eq(A, B): return all(A[r][c] == B[r][c] for r in range(2) for c in range(2))

tally = {}
def check(name, ok):
    g, b = tally.get(name, (0, 0)); tally[name] = (g + (1 if ok else 0), b + (0 if ok else 1))

def run(N, b):
    t = {7: -5, 9: 1}[N]
    F = K(N); R = W(F, t*t - 256)
    c0 = lambda g: R.el(F.const(g))
    one, zero = c0(G1), c0(G0)
    I_ = c0(GI); w = R.el(F.zero(), F.const(G1))
    pi = R.add(one, I_)
    sg = lambda x: R.sig(x, b)
    def z2N(m):
        m %= 2*N; z = F.mono((m*(N + 1)//2) % N)
        return R.el(z if m % 2 == 0 else F.neg(z))
    h = Fr(1, 2); turns = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            for s3 in (1, -1):
                for s4 in (1, -1):
                    p, q = c0((s1*h, s2*h)), c0((s3*h, s4*h))
                    turns.append([[p, q], [R.sub(zero, R.conj(q)), R.conj(p)]])
    zN = R.el(F.mono(1))
    mus = [("t at the leg 1", R.mul(I_, R.inv(pi))), ("1 - zeta/pi", R.sub(one, R.mul(zN, R.inv(pi)))),
           ("2 + zeta", R.add(c0((Fr(2), Fr(0))), zN)), ("zeta", zN), ("(3+4i)/5", c0((Fr(3, 5), Fr(4, 5)))),
           ("3", c0((Fr(3), Fr(0)))), ("w", w), ("1 + w i", R.add(one, R.mul(w, I_)))]
    Id = [[one, zero], [zero, one]]
    cases = 0
    for fi, Fm in enumerate(turns):
        for m in [m for m in range(1, N) if gcd(m, N) == 1]:
            if not (fi == 0 or m == 1): continue
            cases += 1
            Y = M(R, Fm, [[z2N(-m), zero], [zero, z2N(m)]])
            check("Y* Y = 1", eq(M(R, star(R, Y), Y), Id))
            V, cur = Y, Y
            for _ in range(5):
                cur = [[sg(x) for x in row] for row in cur]; V = M(R, V, cur)
            ly, lx = R.mul(R.add(c0((Fr(t), Fr(0))), w), c0((Fr(1, 16), Fr(0)))), R.mul(R.sub(c0((Fr(t), Fr(0))), w), c0((Fr(1, 16), Fr(0))))
            i12 = R.inv(V[0][1])
            x, y = R.mul(R.sub(lx, V[0][0]), i12), R.mul(R.sub(ly, V[0][0]), i12)
            d = R.inv(R.sub(y, x))
            ep = [[R.sub(zero, R.mul(x, d)), d], [R.sub(zero, R.mul(R.mul(x, y), d)), R.mul(y, d)]]
            em = [[R.sub(one, ep[0][0]), R.sub(zero, ep[0][1])], [R.sub(zero, ep[1][0]), R.sub(one, ep[1][1])]]
            check("V e+ = ((t + w)/16) e+  (e+ is the projector of the eigenvalue (t + w)/16)",
                  eq(M(R, V, ep), [[R.mul(ly, a) for a in row] for row in ep]))
            check("e+* = e-  (Lemma 13.9.4(iii) at the level)", eq(star(R, ep), em))
            comb = lambda a1, a2: [[R.add(R.mul(a1, ep[r][s]), R.mul(a2, em[r][s])) for s in range(2)] for r in range(2)]
            sep = [[sg(a) for a in row] for row in ep]
            for name, mu in mus:
                mi, mc = R.inv(mu), R.conj(mu)
                Xpp, Xs, X1 = M(R, comb(mc, mi), Y), M(R, comb(mu, R.inv(mc)), Y), M(R, comb(mu, mi), Y)
                check("Xpp* Xpp = 1", eq(M(R, star(R, Xpp), Xpp), Id))
                check("Xs* Xs = 1", eq(M(R, star(R, Xs), Xs), Id))
                check("det Xpp = c(mu)/mu and det Xs = mu/c(mu)", det(R, Xpp) == R.mul(mc, mi) and det(R, Xs) == R.mul(mu, R.inv(mc)))
                check("X* X = 1 exactly when c(mu) = mu", eq(M(R, star(R, X1), X1), Id) == (mc == mu))
                check("Xpp and Xs carry the stable lines: X sigma(e+) = e+ X", eq(M(R, Xpp, sep), M(R, ep, Xpp)) and eq(M(R, Xs, sep), M(R, ep, Xs)))
    return cases

for N, b in [(7, 3), (7, 5), (9, 2), (9, 5)]:
    print("pair", (N, b), "cases", run(N, b), "x 8 parameters", flush=True)
fails = 0
for name in sorted(tally):
    g, bad = tally[name]; fails += bad
    print("HOLDS" if bad == 0 else "FAILS", g, "of", g + bad, "|", name)
print("FAILS in all:", fails)
sys.exit(1 if fails else 0)
