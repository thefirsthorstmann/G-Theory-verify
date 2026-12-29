#!/usr/bin/env python3
"""27 December 2026. The level points, in exact arithmetic in Q(zeta_4N)[w]/(w^2 - D).

At each of the four pairs (N, b), for a third turn F and a unit momentum m, the twist of the division is
Phi = Y sigma_b with Y = F E_z(m).  With the involution c'' that fixes w = sqrt(D) the program checks:
 A  tr V = t/8 and det V = 1 for V = Phi^6, for all sixteen third turns and all unit momenta;
 B  the stable lines v_x, v_y, their multipliers alpha0, beta0, the Gram matrix of the torus form h, and the
    identity c(alpha0) beta0 eta = sigma_b(eta) of Lemma 13.11.1;
 C  the products of six conjugates that decide the four equations of Proposition 13.11.2 at the legs 1 and 0;
 D  kept forms H_w at the level: the torus form (w = 1), the form of w = i, the two examples of Proposition 13.11.15(iii) and (iv), called C4 and C1''.
Parts B to D run on the cases with the first third turn or with m = 1 (21 per pair); 'pilot' runs one per pair.
Usage: python3 -B <this file> pilot|full        Exit status 1 if any check fails.
"""
import sys
from math import gcd
from fractions import Fraction as Fr
from section_13_11_library_the_field_q_zeta_4n_with_a_square_root_and_its_involution import Ctx, mmul, mmap, mstar, meq, mdet, minv

PAIRS = [(7, 3), (7, 5), (9, 2), (9, 5)]
TR = {7: -5, 9: 1}
tally = {}


def check(name, ok):
    good, bad = tally.get(name, (0, 0))
    tally[name] = (good + (1 if ok else 0), bad + (0 if ok else 1))


def run_pair(N, b, mode):
    t = TR[N]
    C = Ctx(N, t * t - 256)
    one, zero, I_, w, zN = C.num(1), C.num(0), C.x(N), C.w(), C.x(4)
    pi = one + I_
    e = next(k for k in range(1, 4 * N) if k % 4 == 1 and k % N == b)
    assert pow(e, 6, 4 * N) == 1 and all(pow(e, j, 4 * N) != 1 for j in (1, 2, 3))
    sig = lambda a: a.aut(e)
    msig = lambda A: mmap(A, sig)

    def norm6(a):
        out, cur = a, a
        for _ in range(5):
            cur = sig(cur)
            out = out * cur
        return out

    h = Fr(1, 2)
    turns = []
    for s1, s2, s3, s4 in [(a, b_, c, d) for a in (1, -1) for b_ in (1, -1) for c in (1, -1) for d in (1, -1)]:
        p, q = C.num(s1 * h) + C.x(N, s2 * h), C.num(s3 * h) + C.x(N, s4 * h)
        turns.append([[p, q], [-(q.conj()), p.conj()]])
    Id = [[one, zero], [zero, one]]
    detailed = 0
    for fi, F in enumerate(turns):
        for m in [m for m in range(1, N) if gcd(m, N) == 1]:
            Y = mmul(F, [[C.x(-2 * m), zero], [zero, C.x(2 * m)]])
            V, cur = Y, Y
            for _ in range(5):
                cur = msig(cur)
                V = mmul(V, cur)
            check("A  8 tr V = t (-5 at level 7, 1 at level 9)", (V[0][0] + V[1][1]) * C.num(8) == C.num(t))
            check("A  det V = 1 and Y*Y = 1", mdet(V) == one and meq(mmul(mstar(Y), Y), Id))
            if not ((fi == 0 and m == 1) if mode == "pilot" else (fi == 0 or m == 1)):
                continue
            detailed += 1
            lam_y, lam_x = (C.num(t) + w) * C.num(Fr(1, 16)), (C.num(t) - w) * C.num(Fr(1, 16))
            i12 = V[0][1].inv()
            x, y = (lam_x - V[0][0]) * i12, (lam_y - V[0][0]) * i12
            check("B  v_x = (1,x), v_y = (1,y) are eigenvectors of V for (t-w)/16 and (t+w)/16",
                  V[1][0] + V[1][1] * x == lam_x * x and V[1][0] + V[1][1] * y == lam_y * y)
            a0, b0 = Y[0][0] + Y[0][1] * sig(x), Y[0][0] + Y[0][1] * sig(y)
            check("B  Phi(v_x) = alpha0 v_x and Phi(v_y) = beta0 v_y",
                  Y[1][0] + Y[1][1] * sig(x) == a0 * x and Y[1][0] + Y[1][1] * sig(y) == b0 * y)
            check("B  the six conjugates of alpha0 multiply to lambda_x, those of beta0 to lambda_y",
                  norm6(a0) == lam_x and norm6(b0) == lam_y)
            eta = one + x.conj() * y
            check("B  h(v_x,v_x) = h(v_y,v_y) = 0 and eta = h(v_x,v_y) is not 0",
                  (one + x.conj() * x).is_zero() and (one + y.conj() * y).is_zero() and not eta.is_zero())
            check("B  c(alpha0) beta0 eta = sigma_b(eta)   (Lemma 13.11.1 at the level)", a0.conj() * b0 * eta == sig(eta))
            mu1 = I_ * pi.inv()                       # t_a at the leg a = 1, where xi = pi - 1 = i
            al, be = mu1.inv() * a0, mu1 * b0
            check("C  leg 1: t/c(t) = i", mu1 * mu1.conj().inv() == I_)
            check("C  leg 1: the coefficients of (E12) and (E21) have six-conjugate product -1",
                  norm6(al.conj() * be) == -one and norm6(be.conj() * al) == -one)
            nu = (C.num(t) + w) * C.num(Fr(1, 128))
            n22, n11 = norm6(be.conj() * be), norm6(al.conj() * al)
            check("C  leg 1: (E22) product = nu^2, (E11) product = nu^-2, nu = (t+w)/128, neither is 1",
                  n22 == nu * nu and n11 * n22 == one and n22 != one and n11 != one)
            check("C  leg 0: (E12) product is 1; (E22), (E11) products are lambda_y^2, lambda_x^2, not 1",
                  norm6(a0.conj() * b0) == one and norm6(b0.conj() * b0) == lam_y * lam_y
                  and norm6(a0.conj() * a0) == lam_x * lam_x and lam_y * lam_y != one and lam_x * lam_x != one)
            dyx = (y - x).inv()
            ep = [[-(x * dyx), dyx], [-(x * y * dyx), y * dyx]]
            em = [[one - ep[0][0], -ep[0][1]], [-ep[1][0], one - ep[1][1]]]
            check("D  e+ is the projector on v_y along v_x, and its adjoint is 1 - e+",
                  meq(mmul(ep, ep), ep) and ep[0][0] + ep[0][1] * y == one and (ep[0][0] + ep[0][1] * x).is_zero()
                  and meq(mstar(ep), em))
            Pi = minv([[one, one], [x, y]])
            Pis = mstar(Pi)
            form = lambda wv: mmul(Pis, mmul([[zero, wv * eta], [wv.conj() * eta.conj(), zero]], Pi))
            comb = lambda c1, c2: [[c1 * ep[r][s] + c2 * em[r][s] for s in range(2)] for r in range(2)]
            lift = lambda mu: mmul(comb(mu, mu.inv()), Y)
            kept = lambda X, M: meq(mmul(mstar(X), mmul(M, X)), msig(M))
            herm = lambda M: meq(mstar(M), M) and not mdet(M).is_zero()
            check("D  leg 0: X(1) = Y, H_1 is the torus form h, and the twist keeps it",
                  meq(lift(one), Y) and meq(form(one), Id) and kept(Y, Id))
            Mi = form(I_)
            check("D  leg 0: H_i = i(e+ - e-) is hermitian, nondegenerate, kept, and not a multiple of h",
                  meq(Mi, comb(I_, -I_)) and herm(Mi) and kept(Y, Mi) and not Mi[0][1].is_zero())
            X1 = lift(mu1)
            check("D  leg 1: det X = 1 and the torus form is not kept", mdet(X1) == one and not kept(X1, Id))
            al4 = C.num(2) + zN
            mu4, w4 = al4 * sig(al4).inv(), al4.conj() * al4.inv()
            gi = comb(al4.inv(), al4)                 # g^-1 for g = alpha e+ + alpha^-1 e-
            M4, X4 = form(w4), lift(mu4)
            check("D  C4: (g^-1)* g^-1 = H_w with w = c(alpha)/alpha; hermitian, nondegenerate, kept; h not kept; c(w) != w",
                  meq(mmul(mstar(gi), gi), M4) and herm(M4) and kept(X4, M4) and not kept(X4, Id) and w4.conj() != w4)
            u = C.x(4 * ((-2 * pow(b - 1, -1, N)) % N))
            Mc, Xc = form(u.conj()), lift(zN)
            check("D  C1'': u = zeta_N^e, sigma_b(u) = zeta_N^-2 u; u e- + c(u) e+ = H_w with w = c(u); hermitian, nondegenerate, kept; h not kept",
                  sig(u) == C.x(-8) * u and meq(comb(u.conj(), u), Mc) and herm(Mc) and kept(Xc, Mc) and not kept(Xc, Id))
            check("D  sigma_b(w) = (mu/c(mu)) w for the w of C4 and of C1''",
                  sig(w4) == mu4 * mu4.conj().inv() * w4 and sig(u.conj()) == zN * zN * u.conj())
    return detailed


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "pilot"
    print("h1, mode", mode)
    for N, b in PAIRS:
        print("pair", (N, b), "t =", TR[N], "D =", TR[N] ** 2 - 256, "cases of parts B to D:", run_pair(N, b, mode), flush=True)
    fails = 0
    for name in sorted(tally):
        good, bad = tally[name]
        fails += bad
        print("HOLDS" if bad == 0 else "FAILS", good, "of", good + bad, "|", name)
    print("FAILS in all:", fails)
    sys.exit(1 if fails else 0)


main()
