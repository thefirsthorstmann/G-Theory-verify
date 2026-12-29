#!/usr/bin/env python3
"""section_13_11_the_two_orientations_and_their_mixtures_at_the_four_pairs (28 December 2026): exact checks of four statements, R1 and R2 (Corollary 13.11.17j), R3 (Proposition 13.11.17l) and R4 (Proposition 13.11.17n), and of the conjugation
formula of Theorem 13.11.17i(ii), at the four pairs (7, 3), (7, 5), (9, 2), (9, 5).

At the level, iota(G) is Y = F E_z(m) and iota(e') is e+, the projector of V = Y sig(Y) ... sig^5(Y) on its
eigenvalue (t0 + w)/16 along the other, with w^2 = t0^2 - 256 (t0 = -5 at level 7, 1 at level 9); the global model
does not decide which eigenvalue is the 2-adic one of valuation 3, and every identity checked is symmetric in the
choice.  A parameter mu stands for t = xi/pi, so xi = pi mu and c(xi) = -i pi c(mu).
  X''(mu) = (c(mu) e+ + mu^-1 e-) Y ,  Xs(mu) = (mu e+ + c(mu)^-1 e-) Y   (Propositions 13.11.17 and 13.11.17b).
R1: Xs = (mu/c(mu)) X''.   R2: c(X'') = J Xs J^-1, J* J = 1.
R3, in Lq x Lq with c on each factor and e = (1, 0): e X'' + (1-e) Xs keeps h, determinant e c(mu)/mu + (1-e) mu/c(mu),
   value Y at mu = 1.
R4, in Lq x Lq with the involution (x, y) -> (c(y), c(x)) and E = (1, 0), c(E) = 1 - E:
   lambda = E xi + (1-E) i c(xi): c(lambda) = -i lambda; X(lambda) = (lambda/pi) e+ Y + (pi/lambda) e- Y keeps h,
   has determinant 1, value Y at mu = (1, 1); lambda (E c(xi) - i (1-E) xi) = xi c(xi); and in components
   X(lambda) = (X1, X2) with X2 = (X1^T)^-1 conjugated, that is c-of-the-second-factor of X2 transposed times X1 = 1.
13.11.17i(ii): for X = X(mu) = (mu e+ + mu^-1 e-) Y with mu = alpha/sig(alpha), alpha = 2 + zeta, and the form
   M = (g^-1)* g^-1, g = alpha e+ + alpha^-1 e- (Proposition 13.11.15(iii)): X* M X = sig(M), and
   c(X) = c(M)^-1 J X J^-1 sig(c(M)) / det X.  The same formula with M = 1 for X'' and Xs.
Cases: the first third turn with every unit m, and every third turn with m = 1.

Statement of the paper: Theorem 13.11.17i(ii), Corollary 13.11.17j, Propositions 13.11.17l and 13.11.17n.
"""
import sys
from math import gcd
from fractions import Fraction as Fr
from section_13_11_library_the_level_model_and_its_products_with_the_involutions import Lq, Pair, mm, madd, msc, mstar, mconj, mtr, mdet, minv, meq, mid, mJ, mapm

tally = {}
def check(name, ok):
    g, b = tally.get(name, (0, 0)); tally[name] = (g + (1 if ok else 0), b + (0 if ok else 1))

def level_data(L, N, b, F_, m):
    one, zero = L.one(), L.zero()
    def z2N(k):
        k %= 2*N; z = L.zeta((k*(N + 1)//2) % N)
        return z if k % 2 == 0 else L.neg(z)
    Y = mm(L, F_, [[z2N(-m), zero], [zero, z2N(m)]])
    V, cur = Y, Y
    for _ in range(5):
        cur = mapm(cur, lambda x: L.sig(x, b)); V = mm(L, V, cur)
    t0 = {7: -5, 9: 1}[N]; w = L.w()
    ly = L.mul(L.add(L.g(t0), w), L.g(Fr(1, 16))); lx = L.mul(L.sub(L.g(t0), w), L.g(Fr(1, 16)))
    i12 = L.inv(V[0][1])
    x, y = L.mul(L.sub(lx, V[0][0]), i12), L.mul(L.sub(ly, V[0][0]), i12)
    d = L.inv(L.sub(y, x))
    ep = [[L.neg(L.mul(x, d)), d], [L.neg(L.mul(L.mul(x, y), d)), L.mul(y, d)]]
    em = madd(L, mid(L), msc(L, L.g(-1), ep))
    check("V e+ = ((t0 + w)/16) e+", meq(mm(L, V, ep), msc(L, ly, ep)))
    check("e+* = e-", meq(mstar(L, ep), em))
    return Y, ep, em

def run(N, b):
    L = Lq(N, {7: -5, 9: 1}[N]**2 - 256)
    one, zero, I_ = L.one(), L.zero(), L.g(0, 1)
    pi = L.add(one, I_)
    h = Fr(1, 2); turns = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            for s3 in (1, -1):
                for s4 in (1, -1):
                    p, q = L.g(s1*h, s2*h), L.g(s3*h, s4*h)
                    turns.append([[p, q], [L.neg(L.conj(q)), L.conj(p)]])
    zN = L.zeta(1)
    mus = [L.mul(I_, L.inv(pi)), L.sub(one, L.mul(zN, L.inv(pi))), L.add(L.g(2), zN), L.g(Fr(3, 5), Fr(4, 5)),
           L.add(one, L.mul(L.w(), I_))]
    cases = 0
    for fi, F_ in enumerate(turns):
        for m in [m for m in range(1, N) if gcd(m, N) == 1]:
            if not (fi == 0 or m == 1): continue
            cases += 1
            Y, ep, em = level_data(L, N, b, F_, m)
            J = mJ(L)
            check("J* J = 1", meq(mm(L, mstar(L, J), J), mid(L)))
            comb = lambda R, a1, a2, P, Q, Yv: mm(R, madd(R, msc(R, a1, P), msc(R, a2, Q)), Yv)
            for mu in mus:
                cm = L.conj(mu)
                Xpp = comb(L, cm, L.inv(mu), ep, em, Y); Xs = comb(L, mu, L.inv(cm), ep, em, Y)
                check("R1: Xs = (mu/c(mu)) X''", meq(Xs, msc(L, L.mul(mu, L.inv(cm)), Xpp)))
                check("R2: c(X'') = J Xs J^-1", meq(mconj(L, Xpp), mm(L, mm(L, J, Xs), minv(L, J))))
                for X in (Xpp, Xs):
                    check("13.11.17i(ii) with M = 1: c(X) = J X J^-1 / det X",
                          meq(mconj(L, X), msc(L, L.inv(mdet(L, X)), mm(L, mm(L, J, X), minv(L, J)))))
            # R3 in the product ring with c on each factor
            P = Pair(L, 'comp'); e = P.mk(one, zero); f = P.mk(zero, one)
            Pe = lambda A: mapm(A, P.emb)
            for k in range(len(mus) - 1):
                mu = P.mk(mus[k], mus[k + 1]); cm = P.conj(mu)
                Xpp = comb(P, cm, P.inv(mu), Pe(ep), Pe(em), Pe(Y)); Xs = comb(P, mu, P.inv(cm), Pe(ep), Pe(em), Pe(Y))
                X3 = madd(P, msc(P, e, Xpp), msc(P, f, Xs))
                check("R3: e X'' + (1-e) Xs keeps h", meq(mm(P, mstar(P, X3), X3), mid(P)))
                check("R3: det = e c(mu)/mu + (1-e) mu/c(mu)", mdet(P, X3) ==
                      P.add(P.mul(e, P.mul(cm, P.inv(mu))), P.mul(f, P.mul(mu, P.inv(cm)))))
            o = P.one()
            X3 = madd(P, msc(P, e, comb(P, o, o, Pe(ep), Pe(em), Pe(Y))), msc(P, f, comb(P, o, o, Pe(ep), Pe(em), Pe(Y))))
            check("R3: value Y at mu = 1", meq(X3, Pe(Y)))
            # R4 in the product ring with the exchange involution
            S = Pair(L, 'swap'); E = S.mk(one, zero); Ec = S.mk(zero, one)
            check("R4: c(E) = 1 - E", S.conj(E) == Ec)
            Se = lambda A: mapm(A, S.emb)
            piS, iS = S.emb(pi), S.emb(I_)
            for k in range(len(mus)):
                for k2 in (k, (k + 2) % len(mus)):
                    mu = S.mk(mus[k], mus[k2]); xi = S.mul(piS, mu); cxi = S.conj(xi)
                    lam = S.add(S.mul(E, xi), S.mul(Ec, S.mul(iS, cxi)))
                    check("R4: c(lambda) = -i lambda", S.conj(lam) == S.mul(S.neg(iS), lam))
                    X4 = comb(S, S.mul(lam, S.inv(piS)), S.mul(piS, S.inv(lam)), Se(ep), Se(em), Se(Y))
                    check("R4: X(lambda) keeps h", meq(mm(S, mstar(S, X4), X4), mid(S)))
                    check("R4: det X(lambda) = 1", mdet(S, X4) == S.one())
                    check("R4: lambda (E c(xi) - i (1-E) xi) = xi c(xi)",
                          S.mul(lam, S.sub(S.mul(E, cxi), S.mul(iS, S.mul(Ec, xi)))) == S.mul(xi, cxi))
                    X1 = mapm(X4, lambda a: a[0]); X2 = mapm(X4, lambda a: a[1])
                    check("R4: in components, c(X2)^T X1 = 1", meq(mm(L, mtr(mconj(L, X2)), X1), mid(L)))
            mu = S.one(); xi = S.mul(piS, mu); cxi = S.conj(xi)
            lam = S.add(S.mul(E, xi), S.mul(Ec, S.mul(iS, cxi)))
            check("R4: lambda = pi at mu = 1", lam == piS)
            # 13.11.17i(ii) with a form that is not constant (Proposition 13.11.15(iii))
            al = L.add(L.g(2), zN); mu = L.mul(al, L.inv(L.sig(al, b)))
            X = comb(L, mu, L.inv(mu), ep, em, Y)
            g = madd(L, msc(L, al, ep), msc(L, L.inv(al), em)); gi = minv(L, g)
            M = mm(L, mstar(L, gi), gi); sM = mapm(M, lambda a: L.sig(a, b))
            check("13.11.15(iii): X* M X = sig(M)", meq(mm(L, mm(L, mstar(L, X), M), X), sM))
            check("M* = M", meq(mstar(L, M), M))
            cM = mconj(L, M)
            rhs = msc(L, L.inv(mdet(L, X)), mm(L, mm(L, mm(L, minv(L, cM), J), mm(L, X, minv(L, J))), mapm(cM, lambda a: L.sig(a, b))))
            check("13.11.17i(ii): c(X) = c(M)^-1 J X J^-1 sig(c(M)) / det X", meq(mconj(L, X), rhs))
    return cases

for N, b in [(7, 3), (7, 5), (9, 2), (9, 5)]:
    print("pair", (N, b), "cases", run(N, b), flush=True)
fails = 0
for name in sorted(tally):
    g, bad = tally[name]; fails += bad
    print("HOLDS" if bad == 0 else "FAILS", g, "of", g + bad, "|", name)
print("FAILS in all:", fails)
sys.exit(1 if fails else 0)
