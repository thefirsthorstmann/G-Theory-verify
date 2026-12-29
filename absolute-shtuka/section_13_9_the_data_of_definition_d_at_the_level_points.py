#!/usr/bin/env python3
"""Finite check, in exact arithmetic in Q(zeta_4N) and in its extension by a square root w of D.

At each pair (N, b) = (7,3), (7,5), (9,2), (9,5), for the sixteen matrices of the eight third turns and the twelve
momenta m modulo 2N prime to N, with Y = F E_z(m) of Definition 6.1 (the value at s = zeta_2N of G = F E_s(m)):
 1. the letter has order 6; the Frobenius elements at 2, 3, 5, 7 are the stated powers of it;
 2. det Y = 1; (1+i) Y and (1+i) Y^-1 are integral; Y* Y = 1 for complex conjugation;
 3. Y is not integral at any place over 2 (so each crossing over 2 is a leg of one coroot);
 4. at p = 3, 5, 7 the denominators of Y, of Y^-1 and of the matrix of Phi^k (sigma_p = gamma^k) are powers of 2,
    and the determinants are 1: the twist and the structure at p are invertible modulo p (no leg over p);
 5. the step V = (Y sigma_b)^6 has V* V = 1 and 8 tr V = -5 (level 7) or 1 (level 9); D = t^2 - 256 = 1 mod 8;
 6. with S = (16 V - t)/w and e+ = (1 + S)/2: e+ is an idempotent, V e+ = ((t + w)/16) e+, Y sigma_b(e+) = e+ Y;
    the adjoint of e+ is e- for the involution fixing w and e+ for the involution negating w;
 7. for X = (mu e+ + mu^-1 e-) Y and six values of mu: X* X = Y* ((mu/mu-bar) e+ + (mu-bar/mu) e-) Y for the
    involution fixing w, and X* X = Y* (mu mu-bar e+ + (mu mu-bar)^-1 e-) Y for the one negating w; X* X = 1
    exactly when mu = mu-bar, respectively mu mu-bar = 1 (on a subset of the cases, stated in the output);
 8. the inverse twist: with b' the inverse of b modulo N, r' odd and congruent to b', g = E_z(-r' m):
    g^-1 sigma_b'(Y^-1) sigma_b'(g) = F^-1 E_z(-r'^2 m), F^-1 is one of the sixteen matrices, and the step of
    that walk is g^-1 V^-1 g;
 9. the images zeta_N^(m r^j) - 1 of the generators of Sigma have norm a power of l (7 or 3), also for 3 | m;
10. 29 = 1 mod 28 and 37 = 1 mod 36 are primes; the four classes of r modulo 126."""
import os
import sys
from itertools import product
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_13_9_library_exact_arithmetic_in_q_zeta_4n_and_a_quadratic_extension import K, K2, mmul, madd, meq, mmap, mscal, mdet, madj, mstar, mident, gcd

COUNT, FAIL = {}, []


def check(name, ok):
    COUNT[name] = COUNT.get(name, 0) + 1
    if not ok:
        FAIL.append(name)


def letter(N, b):          # e with x -> x^e equal to sigma_b on Q(zeta_N, i): e = 1 mod 4 and e = b mod N
    return next(e for e in range(1, 4 * N) if e % 4 == 1 and e % N == b % N)


def third_turns(k):        # (e0 + i(e1 sx + e2 sy + e3 sz))/2 = [[e0 + i e3, e2 + i e1], [-e2 + i e1, e0 - i e3]]/2
    g = lambda re, im: k.add(k.x(0, re, 2), k.x(k.N, im, 2))
    return [((g(e0, e3), g(e2, e1)), (g(-e2, e1), g(e0, -e3))) for e0, e1, e2, e3 in product((1, -1), repeat=4)]


def Ez(k, m):
    return ((k.x(-2 * m), k.zero), (k.zero, k.x(2 * m)))


def pow2(u):
    return u[1] & (u[1] - 1) == 0


def nonzero_at(u, g):      # u integral; its image in F_2[x]/g is not zero
    c = [p % 2 for p in u[0]]
    for j in range(len(c) - 1, len(g) - 2, -1):
        if c[j]:
            for i, gi in enumerate(g):
                c[j - len(g) + 1 + i] ^= gi
    return any(c)


PLACES = {7: [[1, 1, 0, 1], [1, 0, 1, 1]], 9: [[1, 0, 0, 1, 0, 0, 1]]}
FROB = {(7, 3): {2: 2, 3: 1, 5: 5}, (7, 5): {2: 4, 3: 5, 5: 1}, (9, 2): {2: 1, 5: 5, 7: 4}, (9, 5): {2: 5, 5: 1, 7: 2}}
for N, b in [(7, 3), (7, 5), (9, 2), (9, 5)]:
    k, L, e, ell = K(N), 4 * N, letter(N, b), (7 if N == 7 else 3)
    I2, pi, tval = mident(k), k.add(k.one, k.x(N)), (-5 if N == 7 else 1)
    D = tval * tval - 256
    k2 = K2(k, D)
    up = lambda A: mmap(lambda u: (u, k.zero), A)
    sig = lambda A, j=1: mmap(lambda u: k.aut(u, pow(e, j, L)), A)
    star = lambda A: mstar(k.conj, A)
    check('1 the letter has order 6', pow(e, 6, L) == 1 and all(pow(e, j, L) != 1 for j in range(1, 6)))
    for p, kp in FROB[(N, b)].items():
        check('1 sigma_p is the stated power of the letter', pow(b, kp, N) == p % N)
    check('5 D is -231 or -255 and is 1 modulo 8', D == (-231 if N == 7 else -255) and D % 8 == 1)
    bp = next(c for c in range(1, N) if (b * c) % N == 1)
    ep, rp = letter(N, bp), (bp if bp % 2 else bp + N)
    check('8 the two letters of a level are inverse to each other', (e * ep) % L == 1 and {b, bp} == ({3, 5} if N == 7 else {2, 5}))
    sigp = lambda A: mmap(lambda u: k.aut(u, ep), A)
    turns = third_turns(k)
    units = [m for m in range(1, 2 * N) if gcd(m, N) == 1]
    for m in units + ([3, 6, 12, 15] if N == 9 else []):
        for j in range(6):
            u, n = k.sub(k.x(4 * m * pow(b, j, N)), k.one), k.one
            for a in range(1, L):
                if gcd(a, L) == 1:
                    n = k.mul(n, k.aut(u, a))
            q = k.rational(n)
            while q is not None and q > 1 and q.denominator == 1 and q % ell == 0:
                q = q / ell
            check('9 the image of a generator of Sigma has norm a power of l, not 1', q == 1 and k.rational(n) > 1)
    for fi, F in enumerate(turns):
        for m in units:
            Y = mmul(k, F, Ez(k, m))
            Yi = madj(k, Y)
            check('2 det Y = 1', k.eq(mdet(k, Y), k.one))
            check('2 Y* Y = 1', meq(k, mmul(k, star(Y), Y), I2))
            piY, piYi = mscal(k, pi, Y), mscal(k, pi, Yi)
            check('2 (1+i)Y and (1+i)Y^-1 are integral', all(u[1] == 1 for M in (piY, piYi) for row in M for u in row))
            for g in PLACES[N]:
                check('3 Y has a pole at each place over 2', any(nonzero_at(u, g) for row in piY for u in row))
            pw = [I2]
            for j in range(6):
                pw.append(mmul(k, pw[-1], sig(Y, j)))
            for p, kp in FROB[(N, b)].items():
                Q = pw[kp]
                check('4 the structure at p has determinant 1 and denominators powers of 2',
                      k.eq(mdet(k, Q), k.one) and all(pow2(u) for M in (Q, madj(k, Q)) for row in M for u in row))
            check('4 Y and Y^-1 have denominators powers of 2', all(pow2(u) for M in (Y, Yi) for row in M for u in row))
            V = pw[6]
            check('5 V* V = 1', meq(k, mmul(k, star(V), V), I2))
            check('5 8 tr V is -5 at level 7 and 1 at level 9', k.rational(k.add(V[0][0], V[1][1])) * 8 == tval)
            half = k.x(0, 1, 2)
            Sv = mscal(k, k.x(0, -1, -2 * D), madd(k, mscal(k, k.x(0, 16), V), mscal(k, k.x(0, -tval), I2)))
            ePl = tuple(tuple((half if i == j else k.zero, Sv[i][j]) for j in (0, 1)) for i in (0, 1))
            eMi = tuple(tuple((half if i == j else k.zero, k.neg(Sv[i][j])) for j in (0, 1)) for i in (0, 1))
            check('6 e+ is an idempotent and e+ + e- = 1', meq(k2, mmul(k2, ePl, ePl), ePl) and meq(k2, madd(k2, ePl, eMi), mident(k2)))
            nu = (k.x(0, tval, 16), k.x(0, 1, 16))
            check('6 V e+ = ((t + w)/16) e+', meq(k2, mmul(k2, up(V), ePl), mscal(k2, nu, ePl)))
            sePl = mmap(lambda u: (k.aut(u[0], e), k.aut(u[1], e)), ePl)
            check('6 Y sigma_b(e+) = e+ Y', meq(k2, mmul(k2, up(Y), sePl), mmul(k2, ePl, up(Y))))
            check('6 adjoint of e+ is e- when w is fixed', meq(k2, mstar(k2.conj_fix, ePl), eMi))
            check('6 adjoint of e+ is e+ when w is negated', meq(k2, mstar(k2.conj_cm, ePl), ePl))
            g, gi = Ez(k, -rp * m), Ez(k, rp * m)
            lhs = mmul(k, mmul(k, gi, sigp(Yi)), sigp(g))
            Fi = madj(k, F)
            check('8 the inverse twist is the walk (F^-1, -r\'^2 m) of the other letter', meq(k, lhs, mmul(k, Fi, Ez(k, -rp * rp * m))))
            check('8 F^-1 is one of the sixteen matrices and -r\'^2 m is prime to N', any(meq(k, Fi, T) for T in turns) and gcd(rp * rp * m, N) == 1)
            V2 = I2
            for j in range(6):
                V2 = mmul(k, V2, mmap(lambda u: k.aut(u, pow(ep, j, L)), lhs))
            check('8 the step of that walk is g^-1 V^-1 g', meq(k, V2, mmul(k, mmul(k, gi, madj(k, V)), g)))
            if m in units[:2] or fi == 0:
                zN, i_ = k.x(4), k.x(N)
                mus = [(k.one, k.one), (k.x(0, -1), k.x(0, -1)), (zN, k.x(-4)), (k.x(0, 2), half),
                       (k.add(k.x(0, 3, 5), k.x(N, 4, 5)), k.add(k.x(0, 3, 5), k.x(N, -4, 5))), (pi, k.add(half, k.x(N, -1, 2)))]
                for mu, mui in mus:
                    check('7 the sample mu and its inverse', k.eq(k.mul(mu, mui), k.one))
                    lift = lambda u: (u, k.zero)
                    X = mmul(k2, madd(k2, mscal(k2, lift(mu), ePl), mscal(k2, lift(mui), eMi)), up(Y))
                    mub, muib = k.conj(mu), k.conj(mui)
                    for name, cj, cp, cm in (('fixed', k2.conj_fix, k.mul(mu, muib), k.mul(mub, mui)),
                                             ('negated', k2.conj_cm, k.mul(mu, mub), k.mul(mui, muib))):
                        U = mmul(k2, mstar(cj, X), X)
                        mid = madd(k2, mscal(k2, lift(cp), ePl), mscal(k2, lift(cm), eMi))
                        check('7 formula for X* X, w ' + name, meq(k2, U, mmul(k2, mmul(k2, up(star(Y)), mid), up(Y))))
                        pred = k.eq(mu, mub) if name == 'fixed' else k.eq(k.mul(mu, mub), k.one)
                        check('7 X* X = 1 exactly when predicted, w ' + name, meq(k2, U, mident(k2)) == pred)
                        COUNT['7 fibres that keep the form, w ' + name] = COUNT.get('7 fibres that keep the form, w ' + name, 0) + int(pred)
for p, md in ((29, 28), (37, 36)):
    check('10 the prime of the example is 1 modulo 4N', p % md == 1 and all(p % q for q in range(2, p)))
for (b7, b9), r in {(3, 2): 101, (3, 5): 59, (5, 2): 47, (5, 5): 5}.items():
    check('10 the class of r modulo 126', r % 2 == 1 and r % 7 == b7 and r % 9 == b9 and letter(7, b7) % 14 == r % 14 and letter(9, b9) % 18 == r % 18)
check('10 the four classes are inverse in pairs', (101 * 5) % 126 == 1 and (59 * 47) % 126 == 1)
for name in sorted(COUNT):
    print('%6d  %s' % (COUNT[name], name))
print('FAILURES: %d %s' % (len(FAIL), sorted(set(FAIL))))
print('ALL CHECKS HOLD' if not FAIL else 'SOME CHECKS FAIL')
sys.exit(1 if FAIL else 0)
