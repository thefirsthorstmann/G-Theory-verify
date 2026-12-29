#!/usr/bin/env python3
"""27 December 2026. At the level, in exact arithmetic in Q(zeta_4N)[w]/(w^2 - D).

With e+ the projector on v_y along v_x, Y = F E_z(m), and a parameter mu:
   X(mu)   = (mu e+ + mu^-1 e-) Y      the matrix of the lifted twist (determinant one, one leg);
   X''(mu) = (c(mu) e+ + mu^-1 e-) Y   the split lift with the conjugate pair of legs (Proposition 13.11.17).
 E  X''(mu) keeps the torus form h (X''* X'' = 1) and det X'' = c(mu)/mu, for every mu of a list;
    X(mu) keeps h exactly for the mu of the list fixed by c.
 F  for the legs beta = zeta_N^j of the frame of the level (and beta = 0): kappa = product of the six conjugates
    of t = 1 - [beta]/pi; a unit solution of sigma_b(w) = (t/c(t)) w exists exactly when c(kappa) = kappa.
The involution is c'', which fixes w.  Cases: the first third turn with every unit m, every third turn with m = 1.
Usage: python3 -B <this file>        Exit status 1 if any check fails.
"""
import sys
from math import gcd
from fractions import Fraction as Fr
from section_13_11_library_the_field_q_zeta_4n_with_a_square_root_and_its_involution import Ctx, mmul, mmap, mstar, meq, mdet

PAIRS = [(7, 3), (7, 5), (9, 2), (9, 5)]
TR = {7: -5, 9: 1}
tally = {}


def check(name, ok):
    good, bad = tally.get(name, (0, 0))
    tally[name] = (good + (1 if ok else 0), bad + (0 if ok else 1))


def run_pair(N, b):
    t = TR[N]
    C = Ctx(N, t * t - 256)
    one, zero, I_, w, zN = C.num(1), C.num(0), C.x(N), C.w(), C.x(4)
    pi = one + I_
    e = next(k for k in range(1, 4 * N) if k % 4 == 1 and k % N == b)
    sig = lambda a: a.aut(e)
    msig = lambda A: mmap(A, sig)

    def norm6(a):
        out, cur = a, a
        for _ in range(5):
            cur = sig(cur)
            out = out * cur
        return out

    # part F: the legs beta = zeta_N^j and beta = 0 of the frame of the level
    for j in [None] + list(range(N)):
        tb = one if j is None else one - C.x(4 * j) * pi.inv()
        kap = norm6(tb)
        rational = not any(kap.v) and all(kap.u[k] == 0 for k in range(C.d) if k not in (0, N))
        real = kap.conj() == kap
        print("  pair", (N, b), "leg", "0" if j is None else "zeta_N^%d" % j, ": kappa =", kap.u[0], "+ (", kap.u[N], ") i",
              "| in Q(i):", rational, "| c(kappa) = kappa:", real)
        check("F  kappa lies in Q(i)", rational)
        check("F  c(kappa) = kappa exactly at the leg 0", real == (j is None))
        check("F  the six conjugates of t/c(t) multiply to kappa/c(kappa)", norm6(tb * tb.conj().inv()) == kap * kap.conj().inv())
    h = Fr(1, 2)
    turns = []
    for s1, s2, s3, s4 in [(a, b_, c, d) for a in (1, -1) for b_ in (1, -1) for c in (1, -1) for d in (1, -1)]:
        p, q = C.num(s1 * h) + C.x(N, s2 * h), C.num(s3 * h) + C.x(N, s4 * h)
        turns.append([[p, q], [-(q.conj()), p.conj()]])
    Id = [[one, zero], [zero, one]]
    mus = [("(1+i)/2, the leg 1", I_ * pi.inv()), ("1 - zeta_N/pi, the leg zeta_N", one - zN * pi.inv()),
           ("2 + zeta_N", C.num(2) + zN), ("zeta_N", zN), ("(3+4i)/5", C.num(Fr(3, 5)) + C.x(N, Fr(4, 5))),
           ("3", C.num(3)), ("zeta_N + 1/zeta_N", zN + zN.conj()), ("w = sqrt(D)", w)]
    cases = 0
    for fi, F in enumerate(turns):
        for m in [m for m in range(1, N) if gcd(m, N) == 1]:
            if not (fi == 0 or m == 1):
                continue
            cases += 1
            Y = mmul(F, [[C.x(-2 * m), zero], [zero, C.x(2 * m)]])
            V, cur = Y, Y
            for _ in range(5):
                cur = msig(cur)
                V = mmul(V, cur)
            lam_y, lam_x = (C.num(t) + w) * C.num(Fr(1, 16)), (C.num(t) - w) * C.num(Fr(1, 16))
            i12 = V[0][1].inv()
            x, y = (lam_x - V[0][0]) * i12, (lam_y - V[0][0]) * i12
            dyx = (y - x).inv()
            ep = [[-(x * dyx), dyx], [-(x * y * dyx), y * dyx]]
            em = [[one - ep[0][0], -ep[0][1]], [-ep[1][0], one - ep[1][1]]]
            comb = lambda c1, c2: [[c1 * ep[r][s] + c2 * em[r][s] for s in range(2)] for r in range(2)]
            for name, mu in mus:
                mi = mu.inv()
                X2 = mmul(comb(mu.conj(), mi), Y)
                X1 = mmul(comb(mu, mi), Y)
                check("E  X''(mu)* X''(mu) = 1: the lift with the conjugate pair of legs keeps the torus form",
                      meq(mmul(mstar(X2), X2), Id))
                check("E  det X''(mu) = c(mu)/mu and det X(mu) = 1", mdet(X2) == mu.conj() * mi and mdet(X1) == one)
                check("E  X(mu) keeps the torus form exactly when c(mu) = mu",
                      meq(mmul(mstar(X1), X1), Id) == (mu.conj() == mu))
                check("E  X''(mu) sigma_b commutes with e+ (the two lines are stable)", meq(mmul(X2, msig(ep)), mmul(ep, X2)))
    return cases


def main():
    print("h2")
    for N, b in PAIRS:
        print("pair", (N, b), "cases of part E:", run_pair(N, b), "x 8 parameters", flush=True)
    fails = 0
    for name in sorted(tally):
        good, bad = tally[name]
        fails += bad
        print("HOLDS" if bad == 0 else "FAILS", good, "of", good + bad, "|", name)
    print("FAILS in all:", fails)
    sys.exit(1 if fails else 0)


main()
