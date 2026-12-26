"""The canonical lift on the toric line keeps its leg at 2 within the class (24 December 2026).

The program tests the requirement that the legs move in a family, on the field's terms, with clause 5 of Definition
F taken as the canonical lift (Proposition 13.1.7). Builds on Proposition 9.18': the closed
form X_can = (1/2)[(t + 1/t) + (t - 1/t) S] F E_z(m), t = lambda/pi, S = (16 V + 5)/omega, omega^2 = -231,
the letter extended to K' = K(omega) by fixing omega, with F E_z(m) sigma_b(S) = S F E_z(m) (subsection 13.3);
and on section_13_1_proposition_13_1_7_the_leg_on_the_toric_line_and_where_it_can_go.py (the letter-compatible points u = beta of the toric line, beta = c0^-1 for b = 3, c0^5 for b = 5).
Field: K = Q(zeta_28), elements of K' written x + y omega with x, y in K; complex conjugation fixes nothing
but sends omega to -omega and z to z^-1.

Pinned, all exact, over all 16 third turns, the 6 odd momenta m modulo 14 prime to 7, both letters and the
7 letter lifts c0 in mu_7 (1344 fibres) and the 192 walks:
- S^2 = 1 and F E_z(m) sigma_b(S) = S F E_z(m) (the identity of subsection 13.3, rechecked); the walk's step V0 has trace
  -5/8 and determinant 1, and S is +1 on the eigenline of nu = (-5 + omega)/16.
- At the compatible point beta the step of the closed form is V = M(t) M(sigma t) ... M(sigma^5 t) V0, with
  M(s) = (1/2)[(s + 1/s) + (s - 1/s) S]; its eigenvalues are T nu and T^-1 nu-bar with T = t sigma(t) ...
  sigma^5(t) in Q(i).
- T conj(T) = N_K/Q(pi - beta)/2^6: 113/64 for beta in mu_7 other than 1, and 1/64 for beta = 1. Neither is 1.
- The trace of V is not fixed by complex conjugation at any of the 1344 fibres, so no nondegenerate hermitian
  form is preserved. The criterion behind it, proved for Proposition 13.1.7 and checked here in both directions for
  lambda = pi - zeta (all 28 values zeta in mu_28) and lambda = pi zeta: the trace of the step of the closed
  form at a value lambda of the leg section is fixed by complex conjugation exactly when
  N_K/Q(lambda) = 2^6.

READING, open (may or may not be physics in terms of our current understanding): none is made here.
"""

from fractions import Fraction as Fr
import sys

import sympy as sp

FAILS = []


def check(cond, label):
    print(("PASS  " if cond else "FAIL  ") + label)
    if not cond:
        FAILS.append(label)


Z = sp.symbols('z')
PHI = [int(c) for c in reversed(sp.Poly(sp.cyclotomic_poly(28, Z), Z).all_coeffs())]
DEG = len(PHI) - 1


def red(c):
    c = list(c)
    while len(c) > DEG:
        lead = c.pop()
        if lead:
            base = len(c) - DEG
            for t in range(DEG):
                c[base + t] -= lead * PHI[t]
    return c + [Fr(0)] * (DEG - len(c))


def el(d):
    c = [Fr(0)] * 28
    for e, v in d.items():
        c[e % 28] += Fr(v)
    return red(c)


def add(a, b):
    return [x + y for x, y in zip(a, b)]


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def neg(a):
    return [-x for x in a]


def scal(q, a):
    return [Fr(q) * x for x in a]


def mul(a, b):
    c = [Fr(0)] * (2 * DEG)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[i + j] += x * y
    return red(c)


def aut(a, e):
    c = [Fr(0)] * 28
    for j, x in enumerate(a):
        if x:
            c[(e * j) % 28] += x
    return red(c)


def iszero(a):
    return all(x == 0 for x in a)


def inverse(a):
    poly = sum(sp.Rational(x.numerator, x.denominator) * Z ** j for j, x in enumerate(a))
    inv = sp.Poly(sp.invert(poly, sp.cyclotomic_poly(28, Z), Z), Z)
    d = {}
    for (e,), cf in inv.terms():
        n_, d_ = sp.fraction(cf)
        d[e] = Fr(int(n_), int(d_))
    return el(d)


def norm_to_Q(a):
    poly = sp.Poly(sum(sp.Rational(x.numerator, x.denominator) * Z ** j for j, x in enumerate(a)), Z)
    return sp.resultant(sp.Poly(sp.cyclotomic_poly(28, Z), Z), poly)


ONE, ZERO = el({0: 1}), el({})
I_ = el({7: 1})
PI = add(ONE, I_)


def zpow(e):
    return el({e % 28: 1})


# K' = K(omega), omega^2 = -231: pairs (x, y) = x + y omega
W2 = Fr(-231)


def P(x, y=None):
    return (x, ZERO if y is None else y)


def padd(p, q):
    return (add(p[0], q[0]), add(p[1], q[1]))


def psub(p, q):
    return (sub(p[0], q[0]), sub(p[1], q[1]))


def pmul(p, q):
    return (add(mul(p[0], q[0]), scal(W2, mul(p[1], q[1]))), add(mul(p[0], q[1]), mul(p[1], q[0])))


def pscal(k, p):
    return (mul(k, p[0]), mul(k, p[1]))


def paut(p, e):  # the letter, fixing omega
    return (aut(p[0], e), aut(p[1], e))


def pconj(p):  # complex conjugation: z -> z^-1, omega -> -omega
    return (aut(p[0], 27), neg(aut(p[1], 27)))


def pzero(p):
    return iszero(p[0]) and iszero(p[1])


def mm(X, Y):
    return [[padd(pmul(X[r][0], Y[0][c]), pmul(X[r][1], Y[1][c])) for c in range(2)] for r in range(2)]


def maut(X, e):
    return [[paut(x, e) for x in row] for row in X]


def mscal(k, X):
    return [[pscal(k, x) for x in row] for row in X]


def madd(X, Y):
    return [[padd(X[r][c], Y[r][c]) for c in range(2)] for r in range(2)]


def meq(X, Y):
    return all(pzero(psub(X[r][c], Y[r][c])) for r in range(2) for c in range(2))


def ptr(X):
    return padd(X[0][0], X[1][1])


def pdet(X):
    return psub(pmul(X[0][0], X[1][1]), pmul(X[0][1], X[1][0]))


IDM = [[P(ONE), P(ZERO)], [P(ZERO), P(ONE)]]
SIG = {3: 17, 5: 5}
KEXP = {3: 2, 5: 1}


def third_turn(signs):
    a0, a1, a2, a3 = signs
    sx = [[ZERO, ONE], [ONE, ZERO]]
    sy = [[ZERO, neg(I_)], [I_, ZERO]]
    sz = [[ONE, ZERO], [ZERO, neg(ONE)]]
    Id = [[ONE, ZERO], [ZERO, ONE]]
    out = [[ZERO, ZERO], [ZERO, ZERO]]
    for s, Mx, wi in ((a0, Id, False), (a1, sx, True), (a2, sy, True), (a3, sz, True)):
        for r in range(2):
            for c in range(2):
                v = mul(I_, Mx[r][c]) if wi else Mx[r][c]
                out[r][c] = add(out[r][c], scal(Fr(s, 2), v))
    return [[P(x) for x in row] for row in out]


def Ez(m):
    return [[P(zpow(-2 * m)), P(ZERO)], [P(ZERO), P(zpow(2 * m))]]


TURNS = [(a0, a1, a2, a3) for a0 in (1, -1) for a1 in (1, -1) for a2 in (1, -1) for a3 in (1, -1)]
MOMENTA = [1, 3, 5, 9, 11, 13]
NU = (el({0: Fr(-5, 16)}), el({0: Fr(1, 16)}))
NUB = (el({0: Fr(-5, 16)}), el({0: Fr(-1, 16)}))
OMEGA_INV = (ZERO, el({0: Fr(-1, 231)}))  # 1/omega = -omega/231

print("== the walk, S and the intertwining identity of subsection 13.3")
ok_walk = ok_S = ok_int = ok_line = True
DATA = {}
for signs in TURNS:
    F = third_turn(signs)
    for m in MOMENTA:
        FE = mm(F, Ez(m))
        for b in (3, 5):
            e = SIG[b]
            V0 = IDM
            cur = FE
            for _ in range(6):
                V0 = mm(V0, cur)
                cur = maut(cur, e)
            if not (pzero(psub(ptr(V0), P(el({0: Fr(-5, 8)})))) and pzero(psub(pdet(V0), P(ONE)))):
                ok_walk = False
            S = [[pmul(OMEGA_INV, padd(pscal(el({0: 16}), V0[r][c]), P(el({0: 5})) if r == c else P(ZERO))) for c in range(2)] for r in range(2)]
            if not meq(mm(S, S), IDM):
                ok_S = False
            if not meq(mm(FE, maut(S, e)), mm(S, FE)):
                ok_int = False
            # S = +1 on the nu-eigenline: (V0 - nu)(S - 1) = 0 and S - 1 kills the nu-bar line: check S V0 relation
            SV = mm(S, V0)
            lhs = madd(mm([[NU, P(ZERO)], [P(ZERO), NU]], madd(IDM, S)), mm([[NUB, P(ZERO)], [P(ZERO), NUB]], madd(IDM, mscal(el({0: -1}), S))))
            if not meq(mscal(el({0: 2}), V0), lhs):
                ok_line = False
            DATA[(signs, m, b)] = (FE, V0, S)
check(ok_walk, "192 walks: the step V0 = (F E_z(m) sigma_b)^6 has trace -5/8 and determinant 1")
check(ok_S, "S = (16 V0 + 5)/omega satisfies S^2 = 1 in all 192 cases")
check(ok_int, "F E_z(m) sigma_b(S) = S F E_z(m) in all 192 cases (subsection 13.3)")
check(ok_line, "2 V0 = nu (1 + S) + nu-bar (1 - S): S = +1 on the nu-line, -1 on the nu-bar line, nu = (-5 + omega)/16")

print("== the closed-form canonical lift at the letter-compatible points of the toric line")
ok_fact = ok_T = True
fixed_count = 0
total = 0
Tvals = set()
for (signs, m, b), (FE, V0, S) in DATA.items():
    e = SIG[b]
    k = KEXP[b]
    for s in range(7):
        beta_exp = (-4 * s) % 28 if b == 3 else (20 * s) % 28
        lam = sub(PI, zpow(beta_exp))
        t = mul(lam, inverse(PI))
        tinv = inverse(t)

        def Mt(tt, ttinv):
            a_ = scal(Fr(1, 2), add(tt, ttinv))
            b_ = scal(Fr(1, 2), sub(tt, ttinv))
            return madd([[P(a_), P(ZERO)], [P(ZERO), P(a_)]], mscal(b_, S))

        X = mm(Mt(t, tinv), FE)
        V = IDM
        cur = X
        for _ in range(6):
            V = mm(V, cur)
            cur = maut(cur, e)
        # predicted factorization
        Mprod = IDM
        tt, tti = t, tinv
        Tval = ONE
        for _ in range(6):
            Mprod = mm(Mprod, Mt(tt, tti))
            Tval = mul(Tval, tt)
            tt, tti = aut(tt, e), aut(tti, e)
        if not meq(V, mm(Mprod, V0)):
            ok_fact = False
        # T in Q(i) and T conj(T) = N(lambda)/64
        Tc = aut(Tval, 27)
        TT = mul(Tval, Tc)
        Nl = norm_to_Q(lam)
        if not (TT == el({0: Fr(int(Nl), 64)})):
            ok_T = False
        Tvals.add(str(TT[0]))
        # trace: T nu + T^-1 nu-bar ; conjugation-fixed?
        trV = ptr(V)
        pred = padd(pmul(P(Tval), NU), pmul(P(inverse(Tval)), NUB))
        if not pzero(psub(trV, pred)):
            ok_fact = False
        total += 1
        if pzero(psub(pconj(trV), trV)):
            fixed_count += 1
check(ok_fact, f"{total} fibres: V = M(t) M(sigma t) ... M(sigma^5 t) V0 and tr V = T nu + T^-1 nu-bar exactly")
check(ok_T, "T conj(T) = N_K/Q(pi - beta)/64 at every fibre")
print("   values of T conj(T) met:", sorted(Tvals))
check(Tvals == {"113/64", "1/64"}, "T conj(T) is 113/64 (beta in mu_7, beta != 1) or 1/64 (beta = 1), never 1")
check(fixed_count == 0, f"at none of the {total} fibres is the trace of the step fixed by complex conjugation: no nondegenerate hermitian form is preserved")

print("== the criterion in both directions: conjugation-fixed trace exactly when N(lambda) = 2^6")
ok_crit = True
ncases = 0
for key in list(DATA.keys())[:2] + list(DATA.keys())[-2:]:
    FE, V0, S = DATA[key]
    e = SIG[key[2]]
    lams = [sub(PI, zpow(j)) for j in range(28)] + [mul(PI, zpow(j)) for j in range(28)]
    for lam in lams:
        t = mul(lam, inverse(PI))
        tinv = inverse(t)
        a_ = scal(Fr(1, 2), add(t, tinv))
        b_ = scal(Fr(1, 2), sub(t, tinv))
        X = mm(madd([[P(a_), P(ZERO)], [P(ZERO), P(a_)]], mscal(b_, S)), FE)
        V = IDM
        cur = X
        for _ in range(6):
            V = mm(V, cur)
            cur = maut(cur, e)
        trV = ptr(V)
        fixed = pzero(psub(pconj(trV), trV))
        n64 = (int(norm_to_Q(lam)) == 64)
        ncases += 1
        if fixed != n64:
            ok_crit = False
check(ok_crit, f"{ncases} cases (4 configurations x 56 values of lambda): the trace is conjugation-fixed iff N(lambda) = 64; "
               "never for lambda = pi - zeta, always for lambda = pi zeta")

print()
print("FAILS:", len(FAILS))
sys.exit(1 if FAILS else 0)
