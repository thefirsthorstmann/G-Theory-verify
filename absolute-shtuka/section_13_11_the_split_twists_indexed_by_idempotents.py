#!/usr/bin/env python3
"""section_13_11_the_split_twists_indexed_by_idempotents (28 December 2026): exact checks for Theorems 13.11.17i, 13.11.17m and 13.11.17u.

Part A (sympy, generic 2 x 2 matrices): (Z^T)^-1 = J Z J^-1 / det Z and J^T N^-1 J = N^T / det N.
Part B, at the four pairs, in the ring L^n (L = Q(i)(zeta_N)[w], copied library) whose involution permutes the
factors by an involution s of {0, ..., n-1} and applies complex conjugation; models: n = 3 with s = (0)(1 2), a factor
fixed by the involution and an exchanged pair; n = 4 with s = (0 1)(2 3), two exchanged pairs.  For every idempotent
e (a subset of the factors), lambda_e = e xi + (1 - e) i c(xi), xi = pi mu with a generic mu per factor, and
X_e = i c(lambda_e) iota(P1) + lambda_e^-1 iota(P2) = ((i c(lambda_e)/pi) e+ + (pi/lambda_e) e-) Y.
Checks: X_e* X_e = 1; X_e = Y at mu = 1; det X_e = i c(lambda_e)/lambda_e; det X_e = 1 exactly when c(e) = 1 - e;
c(X_e) = J X_(1 - c(e)) J^-1 (the pull-back, Theorem 13.11.17u(iv)).  Part C: for n = 2 exchanged, every h-keeping twist
(X1, X2) has X2 = (X1^T)^-1 in the coordinates of Theorem 13.11.17m, checked on X_e and on a non-split twist g X_E sig(g)^-1
with g = (g1, (g1^T)^-1).  One third turn, m = 1, at each pair.

Statement of the paper: Theorems 13.11.17i, 13.11.17m and 13.11.17u.
"""
import sys
from fractions import Fraction as Fr
import sympy as sp
from section_13_11_library_the_level_model_and_its_products_with_the_involutions import Lq, mm, madd, msc, mstar, mconj, mtr, mdet, minv, meq, mid, mJ, mapm

tally = {}
def check(name, ok):
    g, b = tally.get(name, (0, 0)); tally[name] = (g + (1 if ok else 0), b + (0 if ok else 1))

# Part A
a, b_, c_, d_ = sp.symbols('a b c d'); Z = sp.Matrix([[a, b_], [c_, d_]]); Jm = sp.Matrix([[0, 1], [-1, 0]])
check("A: (Z^T)^-1 = J Z J^-1 / det Z", sp.simplify((Z.T).inv() - Jm*Z*Jm.inv()/Z.det()) == sp.zeros(2, 2))
check("A: J^T N^-1 J = N^T / det N", sp.simplify(Jm.T*Z.inv()*Jm - Z.T/Z.det()) == sp.zeros(2, 2))

class Prod:
    def __init__(s, L, perm): s.L, s.p, s.n = L, perm, len(perm)
    def emb(s, x): return tuple([x]*s.n)
    def zero(s): return s.emb(s.L.zero())
    def one(s): return s.emb(s.L.one())
    def add(s, x, y): return tuple(s.L.add(u, v) for u, v in zip(x, y))
    def sub(s, x, y): return tuple(s.L.sub(u, v) for u, v in zip(x, y))
    def neg(s, x): return tuple(s.L.neg(u) for u in x)
    def mul(s, x, y): return tuple(s.L.mul(u, v) for u, v in zip(x, y))
    def inv(s, x): return tuple(s.L.inv(u) for u in x)
    def conj(s, x): return tuple(s.L.conj(x[s.p[j]]) for j in range(s.n))
    def idem(s, S): return tuple(s.L.one() if j in S else s.L.zero() for j in range(s.n))

def level_data(L, N, b, F_, m):
    zero = L.zero()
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
    check("e+* = e-", meq(mstar(L, ep), em))
    return Y, ep, em

def level(L, N, b):
    h = Fr(1, 2); p, q = L.g(h, h), L.g(h, h)
    F_ = [[p, q], [L.neg(L.conj(q)), L.conj(p)]]
    return level_data(L, N, b, F_, 1)

def run(N, b):
    L = Lq(N, {7: -5, 9: 1}[N]**2 - 256)
    Y, ep, em = level(L, N, b)
    one, I_ = L.one(), L.g(0, 1); pi = L.add(one, I_); zN = L.zeta(1)
    gen = [L.mul(I_, L.inv(pi)), L.sub(one, L.mul(zN, L.inv(pi))), L.add(L.g(2), zN), L.add(one, L.mul(L.w(), I_))]
    for perm in ((0, 2, 1), (1, 0, 3, 2)):
        P = Prod(L, perm); n = P.n; E = lambda A: mapm(A, P.emb)
        J = mJ(P); piP, iP = P.emb(pi), P.emb(I_)
        for muv in (tuple(gen[:n]), tuple([one]*n)):
            xi = P.mul(piP, muv); cxi = P.conj(xi)
            for mask in range(2**n):
                Sset = {j for j in range(n) if mask >> j & 1}
                e = P.idem(Sset); f = P.sub(P.one(), e)
                cS = {perm[j] for j in Sset}; comp_c = set(range(n)) - cS
                lam = lambda e_, f_: P.add(P.mul(e_, xi), P.mul(f_, P.mul(iP, cxi)))
                le = lam(e, f)
                l2 = P.mul(iP, P.conj(le))
                Xe = mm(P, madd(P, msc(P, P.mul(l2, P.inv(piP)), E(ep)), msc(P, P.mul(piP, P.inv(le)), E(em))), E(Y))
                if muv[0] == one:
                    check("X_e = Y at mu = 1", meq(Xe, E(Y))); continue
                check("X_e keeps h", meq(mm(P, mstar(P, Xe), Xe), mid(P)))
                dt = mdet(P, Xe)
                check("det X_e = i c(lambda_e)/lambda_e", dt == P.mul(l2, P.inv(le)))
                check("det X_e = 1 exactly when c(e) = 1 - e", (dt == P.one()) == (cS == set(range(n)) - Sset))
                e2 = P.idem(comp_c); f2 = P.sub(P.one(), e2); le2 = lam(e2, f2); l22 = P.mul(iP, P.conj(le2))
                X2 = mm(P, madd(P, msc(P, P.mul(l22, P.inv(piP)), E(ep)), msc(P, P.mul(piP, P.inv(le2)), E(em))), E(Y))
                check("c(X_e) = J X_(1-c(e)) J^-1", meq(mconj(P, Xe), mm(P, mm(P, J, X2), minv(P, J))))
    # Part C: two factors exchanged; coordinates (x, y) -> component 0 and the conjugate of component 1
    P = Prod(L, (1, 0)); E = lambda A: mapm(A, P.emb); piP, iP = P.emb(pi), P.emb(I_)
    xi = P.mul(piP, (gen[0], gen[1])); cxi = P.conj(xi)
    e = P.idem({0}); f = P.sub(P.one(), e)
    le = P.add(P.mul(e, xi), P.mul(f, P.mul(iP, cxi)))
    XE = mm(P, madd(P, msc(P, P.mul(le, P.inv(piP)), E(ep)), msc(P, P.mul(piP, P.inv(le)), E(em))), E(Y))
    g1 = [[L.g(1), L.add(L.g(1), zN)], [L.g(0, 1), L.g(2)]]
    g = [[(g1[r][c], minv(L, mtr(mconj(L, g1)))[r][c]) for c in range(2)] for r in range(2)]
    check("C: g = (g1, (c(g1)^T)^-1) keeps h", meq(mm(P, mstar(P, g), g), mid(P)))
    sg = mapm(g, lambda x: P.mul(P.one(), (L.sig(x[0], b), L.sig(x[1], b))))
    Xn = mm(P, mm(P, g, XE), minv(P, sg))
    for X in (XE, Xn):
        check("C: keeps h", meq(mm(P, mstar(P, X), X), mid(P)))
        X1 = mapm(X, lambda x: x[0]); X2c = mapm(X, lambda x: L.conj(x[1]))
        check("C: in coordinates X2 = (X1^T)^-1", meq(X2c, minv(L, mtr(X1))))
    check("C: the conjugated twist is not split (off-diagonal in the stable lines)", not meq(mm(P, Xn, mapm(E(ep), lambda x: P.mul(P.one(), (L.sig(x[0], b), L.sig(x[1], b))))), mm(P, E(ep), Xn)))

for N, b in [(7, 3), (7, 5), (9, 2), (9, 5)]:
    run(N, b); print("pair", (N, b), "done", flush=True)
fails = 0
for name in sorted(tally):
    g, bad = tally[name]; fails += bad
    print("HOLDS" if bad == 0 else "FAILS", g, "of", g + bad, "|", name)
print("FAILS in all:", fails)
sys.exit(1 if fails else 0)
