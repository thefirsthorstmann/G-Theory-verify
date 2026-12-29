"""27 December 2026. Every identity that the gluing uses, for one level N, one letter b and
one lift k of the structure at 2, in every walk.     Usage: python3 <this file> N b k

The walk (F, m) has the crossing Y = F*E_z(m), twist Phi = Y*sigma_b, with F one of the sixteen third-turn matrices
and m modulo 2N prime to N.  For k > 0 put tau = sigma_b and Y0 = Y; for k < 0 put tau = sigma_b^-1 and
Y0 = tau(Y)^-1, so that Y0*tau = Phi^-1.  With n = |k|: Q0 = Y0*tau(Y0)*...*tau^(n-1)(Y0), so Phi^k = Q0*sigma_2;
V0 = (Y0*tau)^6; S0 = (16*V0 - 8*tr V0)/w with w^2 = -D; e+ = (1 + S0)/2, e- = (1 - S0)/2.
The checks are labelled A to G.  All arithmetic is exact (the library beside this file).
"""
import os
import sys
from itertools import product

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_13_1_library_exact_arithmetic_in_q_zeta_28_and_q_zeta_36_with_a_2_adic_square_root import Field

N, b, k = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
L = 28 if N in (7, 14) else 36
D, r0, t8, e2 = (231, 5, -5, 9) if L == 28 else (255, -1, 1, 29)
K = Field(L, D)
K.setroot(r0)
n = abs(k)
eb = [e for e in range(L) if e % N == b % N and e % 4 == 1][0]     # sigma_b: zeta_N -> zeta_N^b, i -> i
et = eb if k > 0 else pow(eb, -1, L)                                 # tau
assert pow(et, n, L) == e2 and pow(et, 6, L) == 1 and pow(eb, k, L) == e2
st = L // (2 * N)                                                    # zeta_2N = z^st
beta = [x for x in range(2 * N) if (st * et - st * x) % L == 0][0]   # tau(zeta_2N) = zeta_2N^beta
print("level %d, letter %d, lift k = %d: n = %d leg(s); sigma_b = z -> z^%d, tau = z -> z^%d, sigma_2 = z -> z^%d;"
      " D = %d, root = %d modulo 128" % (N, b, k, n, eb, et, e2, D, r0))

h, mm, aut = K.q(1, 2), K.mmul, K.maut
lin = lambda p, q: K.mul(h, K.add(K.q(p), K.mul(K.q(q), K.i)))
FR = {a: (lin(a[0], a[3]), lin(a[2], a[1]), lin(-a[2], a[1]), lin(a[0], -a[3])) for a in product((1, -1), repeat=4)}
Ez = lambda m: (K.z(-st * m), K.zero, K.zero, K.z(st * m))
MOM = [m for m in range(2 * N) if all(m % p for p in (2, 3, 7) if N % p == 0 and p != 2) and (N % 2 or m % 2)]
walks = [(a, m) for a in FR for m in MOM]
byY = {}
for a, m in walks:
    byY.setdefault(mm(FR[a], Ez(m)), []).append((a, m))
RES = {}


def rec(label, cond):
    RES.setdefault(label, []).append(bool(cond))


pin, pinv = K.power(K.pi, n), K.power(K.mul(K.pibar, h), n)          # pi^n and pi^-n
pi1, pi1v = K.pi, K.mul(K.pibar, h)
ints = lambda A: all(x[1] == 1 and not any(x[0][12:]) for x in A)    # entries in Z[zeta_L]
zeroM = (K.zero,) * 4
c16, ct8, winv = K.q(16), K.q(-t8), K.mul(K.w, K.q(-1, D))           # 1/w = -w/D
tpow = lambda A, j: aut(A, pow(et, j, L))
val = [None]


def family(Y):
    Y0 = Y if k > 0 else K.adj(aut(Y, et))
    rec("A1  det Y0 = 1, and pi*Y0 has entries in Z[zeta_L]", K.det(Y0) == K.one and ints(K.msc(pi1, Y0)))
    rec("A2  Y0 has least valuation -1 at each place over 2 (it is not integral at 2)", K.mvals(Y0) == val[0](-1))
    if k < 0:
        rec("A3  Y0*tau(Y) = 1: Y0*tau is the inverse of the twist Y*sigma_b", mm(Y0, aut(Y, et)) == K.I)
    Q0 = K.prod([tpow(Y0, j) for j in range(n)])
    Qi = K.adj(Q0)
    rec("B1  det Q0 = 1; pi^n*Q0 and pi^n*Q0^-1 have entries in Z[zeta_L]",
        K.det(Q0) == K.one and ints(K.msc(pin, Q0)) and ints(K.msc(pin, Qi)))
    rec("B2  Q0 has least valuation -n at each place over 2: Phi^k moves the standard lattice by n coroots",
        K.mvals(Q0) == val[0](-n) and K.mvals(Qi) == val[0](-n))
    if k < 0:
        Wn = K.prod([aut(Y, pow(eb, j, L)) for j in range(n)])
        rec("B3  Q0*sigma_2(W) = 1 with Phi^n = W*sigma_b^n: Q0*sigma_2 is Phi^k", mm(Q0, aut(Wn, e2)) == K.I)
    V0 = K.prod([tpow(Y0, j) for j in range(6)])
    V = K.prod([aut(Y, pow(eb, j, L)) for j in range(6)])
    T = K.madd(K.msc(c16, V0), K.msc(ct8, K.I))                      # 16*V0 - 8*tr V0
    rec("C1  tr V0 = %d/8 and det V0 = 1" % t8, K.tr(V0) == K.q(t8, 8) and K.det(V0) == K.one)
    rec("C2  (16*V0 - 8*tr V0)^2 = -D", mm(T, T) == K.msc(K.q(-D), K.I))
    rec("C3  Y0*tau(V0) = V0*Y0 and Q0*sigma_2(V0) = V0*Q0",
        mm(Y0, aut(V0, et)) == mm(V0, Y0) and mm(Q0, aut(V0, e2)) == mm(V0, Q0))
    rec("C4  V0 is the step V = (Y*sigma_b)^6 of the walk for k > 0, and its inverse for k < 0",
        V0 == (V if k > 0 else K.adj(V)))
    S0 = K.msc(winv, T)
    ep = K.msc(h, K.madd(K.I, S0))
    em = K.msc(h, K.madd(K.I, K.msc(K.q(-1), S0)))
    rec("D1  S0^2 = 1; e+ + e- = 1; e+e- = e-e+ = 0; tr e+ = tr e- = 1",
        mm(S0, S0) == K.I and K.madd(ep, em) == K.I and mm(ep, em) == zeroM and mm(em, ep) == zeroM
        and K.tr(ep) == K.one and K.tr(em) == K.one)
    rec("D2  Y0*tau(e+-) = e+-*Y0 and Q0*sigma_2(e+-) = e+-*Q0",
        all(mm(Y0, aut(e, et)) == mm(e, Y0) and mm(Q0, aut(e, e2)) == mm(e, Q0) for e in (ep, em)))
    Yi = K.adj(Y0)
    four = [K.msc(pi1v, mm(ep, Y0)), K.msc(pi1, mm(em, Y0)), K.msc(pi1, mm(Yi, ep)), K.msc(pi1v, mm(Yi, em))]
    fourQ = [K.msc(pinv, mm(ep, Q0)), K.msc(pin, mm(em, Q0)), K.msc(pin, mm(Qi, ep)), K.msc(pinv, mm(Qi, em))]
    rec("E1  e+ and e- have entries in O_2", K.integral(ep) and K.integral(em))
    rec("E2  e+Y0/pi, pi*e-Y0, pi*Y0^-1e+, Y0^-1e-/pi have entries in O_2, each with a unit entry at each place",
        all(K.integral(A) and K.mvals(A) == val[0](0) for A in four))
    rec("E3  e+Q0/pi^n, pi^n*e-Q0, pi^n*Q0^-1e+, Q0^-1e-/pi^n have entries in O_2, each with a unit entry at each place",
        all(K.integral(A) and K.mvals(A) == val[0](0) for A in fourQ))
    K.root = (-K.root) % (1 << K.K)                                  # the other square root of -D
    rec("E4  for the other root none of e+Y0/pi, Y0^-1e-/pi, e+Q0/pi^n, Q0^-1e-/pi^n is integral at 2",
        not any(K.integral(A) for A in (four[0], four[3], fourQ[0], fourQ[3])))
    rec("E5  for the other root the matrices with e+ and e- exchanged are integral at 2",
        all(K.integral(A) for A in (K.msc(pi1v, mm(em, Y0)), K.msc(pi1, mm(ep, Y0)),
                                    K.msc(pinv, mm(em, Q0)), K.msc(pin, mm(ep, Q0)))))
    K.root = (-K.root) % (1 << K.K)
    eY = {1: mm(ep, Y0), -1: mm(em, Y0)}
    eQ = {1: mm(ep, Q0), -1: mm(em, Q0)}
    ok1 = ok2 = True
    tw = {(s_, j): tpow(eY[s_], j) for s_ in (1, -1) for j in range(n)}
    fr = {s_: aut(eY[s_], e2) for s_ in (1, -1)}
    for sg in product((1, -1), repeat=n):
        P1 = K.prod([tw[sg[j], j] for j in range(n)])
        P2 = K.prod([tw[sg[j], j] for j in range(1, n)] + [fr[sg[0]]])
        same = len(set(sg)) == 1
        ok1 = ok1 and P1 == (eQ[sg[0]] if same else zeroM)
        ok2 = ok2 and P2 == (aut(eQ[sg[0]], et) if same else zeroM)
    rec("F1  the 2^n coefficients of X0(c1)*tau(X0)(c2)*...*tau^(n-1)(X0)(cn) are those of (c*e+ + c^-1*e-)*Q0", ok1)
    rec("F2  the 2^n coefficients of X_2*...*X_n*sigma_2(X0)(c1') are those of tau((c*e+ + c^-1*e-)*Q0)", ok2)
    rec("F3  e+Q0 and e-Q0 are not zero", eQ[1] != zeroM and eQ[-1] != zeroM)


val[0] = lambda v: [v] * len(K.places)
for Y in byY:
    family(Y)
if k < 0:                       # G: the inverse twist of the walk (F, m) is conjugate to the twist of another walk
    img = set()
    for a, m in walks:
        Y0 = K.adj(aut(mm(FR[a], Ez(m)), et))
        G, a2, m2 = Ez(-beta * m), (a[0], -a[1], -a[2], -a[3]), (-beta * beta * m) % (2 * N)
        rec("G1  Y0 = G*Y''*tau(G)^-1 with G = E_z(-beta*m) and Y'' = F^-1*E_z(-beta^2*m), a crossing for tau",
            FR[a2] == K.adj(FR[a]) and m2 in MOM and Y0 == K.prod([G, FR[a2], Ez(m2), K.adj(aut(G, et))]))
        img.add((a2, m2))
    rec("G2  (F, m) -> (F^-1, -beta^2*m modulo 2N) is a bijection of the walks (beta = %d)" % beta, img == set(walks))
print("%d walks (F, m): 16 third-turn matrices, %d momenta modulo %d; %d distinct crossing matrices, each from %d walks"
      % (len(walks), len(MOM), 2 * N, len(byY), len(walks) // len(byY)))
bad = 0
for label in sorted(RES):
    r = RES[label]
    bad += r.count(False)
    print("%s  %s  [%d of %d]" % ("PASS" if all(r) else "FAIL", label, r.count(True), len(r)))
print("\nFAILS: %d" % bad)
sys.exit(1 if bad else 0)
