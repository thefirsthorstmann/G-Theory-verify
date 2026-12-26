"""The leg on the toric line, and where it can go (24 December 2026).

The program tests the requirement that the legs move in a family, on the field's terms, computing exactly whatever
can be computed (Proposition 13.1.7). Builds on: the paper's Definition D (clauses 1 to 4) and Proposition 4.3
(purity under a form definite at every complex place), Definition 6.1 (the twist F E_z(a) sigma_b); the global letter
lifts on R[[u]], u -> c0 u^(2^k) with c0 a seventh root of unity, k = 2 for b = 3 and k = 1 for b = 5 (subsection
13.3); the factorization F = A diag(e1/pi, e2/pi^-1) B (Proposition 9.18'); and the place 2 of the two-legged model
(subsection 13.2). Field: K = Q(zeta_28) = Q(zeta_7, i), z = zeta_28,
i = z^7, zeta_7 = z^4, eta = zeta_14 = z^2, pi = 1 + i; the letter sigma_b fixes i and acts on z as
z -> z^17 (b = 3) or z -> z^5 (b = 5); complex conjugation is z -> z^-1.

Pinned, all exact (polynomials in z modulo Phi_28 with rational coefficients; numerical embeddings only as
a second reading of an exact statement):
- Borger's product over Q is discrete: on the divisors of 72 the index of the big Witt lattice W_T(Z) in
  Z^T is 2^a 3^b, so W_T(Z[1/6]) = Z[1/6]^T and the ghost components are disjoint after 6 is inverted.
- Each of the sixteen third turns F = (1/2)(+-1 +- i s_x +- i s_y +- i s_z) factors as
  F = A diag(e1/pi, e1^-1 pi) B with A = [[1,0],[l,1]], B = [[1,r],[0,1]], e1 = pi F_11 and l, r units of
  Z[i]; so the crossing lift X(u) = A diag(e1/lambda, e1^-1 lambda) B E_z(m), lambda = pi - c u, is a
  polynomial family over Z[zeta_7, i][1/7][u, 1/lambda] with X(0) = F E_z(m) and det X = 1, modified
  exactly along the divisor lambda = 0.
- For each letter b in {3, 5} and each c0 in mu_7, the points u = beta in mu_28 with c0 beta^(2^k) =
  sigma_b(beta), the points at which the letter lift u -> c0 u^(2^k) specializes to the letter, are
  exactly one: beta = c0^-1 for b = 3 and beta = c0^5 for b = 5 (so beta = 1 when c0 = 1).
- At beta = 1 and c = 1 the leg section pi - 1 = i is a unit: no leg. At beta in mu_7 other than 1 the
  leg section pi - beta has norm 113 from K to Q, a prime: the fibre has exactly one leg, at a place of
  degree one over 113, and none over 2. 113 = N(Phi_7(1 + i)) = 8^2 + 7^2 arises as a norm and is not read.
- The step V_beta = X(beta) sigma_b(X(beta)) ... sigma_b^5(X(beta)) has determinant 1, and at beta = 0
  its trace is -5/8 (the walk). For each compatible fibre beta != 0 the program decides exactly whether
  the trace of the step is fixed by complex conjugation, which a 2-by-2 map of determinant 1 preserving a
  nondegenerate hermitian form requires (tr V^-1 = conj(tr V), and tr V^-1 = tr V); the count is printed
  and the outcome is read in Proposition 13.1.7, not here.
- The Teichmueller element [a] of W(Z[a]) satisfies F[a] = [a]^2 in ghost coordinates: the base change
  u -> [a] of subsections 13.2 and 13.3 is a point of the toric line with values in Witt vectors at which psi_2(u) = u^2.

READING, open (may or may not be physics in terms of our current understanding): none is made here.
"""

from fractions import Fraction as Fr
from math import gcd
import cmath
import sys

import sympy as sp

FAILS = []


def check(cond, label):
    print(("PASS  " if cond else "FAIL  ") + label)
    if not cond:
        FAILS.append(label)


# ----------------------------------------------------------------------------------------------
# Part A: Borger's product is discrete over Q (index of the big Witt lattice)
# ----------------------------------------------------------------------------------------------


def hnf(rows):
    rows = [list(r) for r in rows if any(r)]
    if not rows:
        return []
    A = rows
    ncols = len(A[0])
    r = 0
    for c in range(ncols):
        piv = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        changed = True
        while changed:
            changed = False
            for i in range(r + 1, len(A)):
                if A[i][c] != 0:
                    a, b = A[r][c], A[i][c]
                    if abs(b) < abs(a):
                        A[r], A[i] = A[i], A[r]
                        a, b = b, a
                    q = b // a
                    A[i] = [x - q * y for x, y in zip(A[i], A[r])]
                    changed = True
        if A[r][c] < 0:
            A[r] = [-x for x in A[r]]
        for i in range(r):
            q = A[i][c] // A[r][c]
            if q:
                A[i] = [x - q * y for x, y in zip(A[i], A[r])]
        r += 1
        if r == len(A):
            break
    return [row for row in A[:r] if any(row)]


def int_kernel(M, n):
    m = len(M)
    aug = [[M[i][j] for i in range(m)] + [1 if t == j else 0 for t in range(n)] for j in range(n)]
    H = hnf(aug)
    return [row[m:] for row in H if all(x == 0 for x in row[:m])]


def ordp(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


print("== Part A: the ghost components of W_T(Z) are disjoint once the primes of T are inverted")
T72 = [t for t in range(1, 73) if 72 % t == 0]
pos = {t: i for i, t in enumerate(T72)}
C, mods = [], []
for j in T72:
    for p in (2, 3):
        if p * j in pos:
            row = [0] * len(T72)
            row[pos[p * j]] += 1
            row[pos[j]] -= 1
            C.append(row)
            mods.append(p ** (1 + ordp(j, p)))
M = [list(C[t]) + [(-mods[t] if s == t else 0) for s in range(len(C))] for t in range(len(C))]
K_ = int_kernel(M, len(T72) + len(C))
L = hnf([row[:len(T72)] for row in K_])
idx = 1
for i, row in enumerate(L):
    idx *= row[i]
a2, a3 = ordp(idx, 2), ordp(idx, 3)
check(idx == 2 ** a2 * 3 ** a3, f"index of W_T(Z) in Z^T on the divisors of 72 is 2^{a2} 3^{a3}: W_T(Z[1/6]) = Z[1/6]^T, "
                               "a disjoint union of copies of Spec Z[1/6] (Borger I 2.7)")

# ----------------------------------------------------------------------------------------------
# Field arithmetic in K = Q(zeta_28)
# ----------------------------------------------------------------------------------------------

Z = sp.symbols('z')
PHI = [int(c) for c in reversed(sp.Poly(sp.cyclotomic_poly(28, Z), Z).all_coeffs())]  # low to high
DEG = len(PHI) - 1  # 12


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
    """element from a dict {exponent: coefficient}"""
    c = [Fr(0)] * 28
    for e, v in d.items():
        c[e % 28] += Fr(v)
    return red(c)


def add(a, b):
    return [x + y for x, y in zip(a, b)]


def neg(a):
    return [-x for x in a]


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def mul(a, b):
    c = [Fr(0)] * (2 * DEG)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[i + j] += x * y
    return red(c)


def scal(q, a):
    return [Fr(q) * x for x in a]


def aut(a, cexp):
    c = [Fr(0)] * 28
    for j, x in enumerate(a):
        if x:
            c[(cexp * j) % 28] += x
    return red(c)


def iszero(a):
    return all(x == 0 for x in a)


ONE = el({0: 1})
ZERO = el({})
I_ = el({7: 1})
PI = add(ONE, I_)
ETA = el({2: 1})


def zpow(e):
    return el({e % 28: 1})


def mm(X, Y):
    return [[add(mul(X[0][0], Y[0][0]), mul(X[0][1], Y[1][0])), add(mul(X[0][0], Y[0][1]), mul(X[0][1], Y[1][1]))],
            [add(mul(X[1][0], Y[0][0]), mul(X[1][1], Y[1][0])), add(mul(X[1][0], Y[0][1]), mul(X[1][1], Y[1][1]))]]


def maut(X, cexp):
    return [[aut(x, cexp) for x in row] for row in X]


def det(X):
    return sub(mul(X[0][0], X[1][1]), mul(X[0][1], X[1][0]))


def tr(X):
    return add(X[0][0], X[1][1])


def inverse(a):
    """inverse in K via sympy (exact)"""
    poly = sum(sp.Rational(x.numerator, x.denominator) * Z ** j for j, x in enumerate(a))
    inv = sp.invert(poly, sp.cyclotomic_poly(28, Z), Z)
    p = sp.Poly(inv, Z)
    d = {}
    for (e,), cf in p.terms():
        d[e] = Fr(int(sp.fraction(cf)[0]), int(sp.fraction(cf)[1]))
    return el(d)


def norm_to_Q(a):
    poly = sp.Poly(sum(sp.Rational(x.numerator, x.denominator) * Z ** j for j, x in enumerate(a)), Z)
    return sp.resultant(sp.Poly(sp.cyclotomic_poly(28, Z), Z), poly)


def embed(a, j):
    w = cmath.exp(2j * cmath.pi * j / 28)
    return sum(float(x) * w ** k for k, x in enumerate(a))


EMB = [j for j in range(1, 28) if gcd(j, 28) == 1]
CONJ = 27
SIG = {3: 17, 5: 5}
KEXP = {3: 2, 5: 1}  # sigma~(u) = c0 u^(2^k)

check(iszero(sub(aut(I_, 17), I_)) and iszero(sub(aut(zpow(4), 17), zpow(12))), "sigma_17 fixes i and sends zeta_7 to zeta_7^3")
check(iszero(sub(aut(I_, 5), I_)) and iszero(sub(aut(zpow(4), 5), zpow(20))), "sigma_5 fixes i and sends zeta_7 to zeta_7^5")

# ----------------------------------------------------------------------------------------------
# Part B: the sixteen third turns and their factorization over Z[i]
# ----------------------------------------------------------------------------------------------

print("== Part B: the sixteen third turns factor as A diag(e1/pi, e1^-1 pi) B over Z[i]")
HALF = Fr(1, 2)
sx = [[ZERO, ONE], [ONE, ZERO]]
sy = [[ZERO, neg(I_)], [I_, ZERO]]
sz = [[ONE, ZERO], [ZERO, neg(ONE)]]


def third_turn(signs):
    a0, a1, a2, a3 = signs
    Id = [[ONE, ZERO], [ZERO, ONE]]
    out = [[ZERO, ZERO], [ZERO, ZERO]]
    for s, Mx, withi in ((a0, Id, False), (a1, sx, True), (a2, sy, True), (a3, sz, True)):
        for r in range(2):
            for c in range(2):
                v = Mx[r][c]
                if withi:
                    v = mul(I_, v)
                out[r][c] = add(out[r][c], scal(Fr(s, 2), v))
    return out


TURNS = []
for a0 in (1, -1):
    for a1 in (1, -1):
        for a2 in (1, -1):
            for a3 in (1, -1):
                TURNS.append(((a0, a1, a2, a3), third_turn((a0, a1, a2, a3))))
F0 = TURNS[0][1]
check(F0[0][0] == el({0: Fr(1, 2), 7: Fr(1, 2)}) and F0[1][0] == el({0: Fr(-1, 2), 7: Fr(1, 2)}),
      "F0 = (1/2)[[1+i, 1+i],[i-1, 1-i]]")

UNITS = [ONE, neg(ONE), I_, neg(I_)]


def is_unit_Zi(a):
    return any(a == u for u in UNITS)


fact_ok = True
FACT = {}
for signs, F in TURNS:
    e1 = mul(PI, F[0][0])
    F11inv = inverse(F[0][0])
    r = mul(F[0][1], F11inv)
    l = mul(F[1][0], F11inv)
    A = [[ONE, ZERO], [l, ONE]]
    B = [[ONE, r], [ZERO, ONE]]
    D0 = [[mul(e1, inverse(PI)), ZERO], [ZERO, mul(inverse(e1), PI)]]
    ok = is_unit_Zi(e1) and is_unit_Zi(r) and is_unit_Zi(l) and mm(mm(A, D0), B) == F and iszero(sub(det(F), ONE))
    fact_ok = fact_ok and ok
    FACT[signs] = (A, B, e1)
check(fact_ok and len(TURNS) == 16, "all 16 third turns: F = A diag(e1/pi, e1^-1 pi) B with e1 = pi F_11, l, r units of Z[i], det F = 1")


def Ez(m):
    return [[zpow(-2 * m), ZERO], [ZERO, zpow(2 * m)]]


def crossing_lift(signs, m, lam):
    """lambda X = A diag(e1, e1^-1 lambda^2) B E_z(m); returns (lambda X) as a matrix"""
    A, B, e1 = FACT[signs]
    D = [[e1, ZERO], [ZERO, mul(inverse(e1), mul(lam, lam))]]
    return mm(mm(mm(A, D), B), Ez(m))


lamX0 = crossing_lift(TURNS[0][0], 1, PI)
check(mm([[inverse(PI), ZERO], [ZERO, inverse(PI)]], lamX0) == mm(F0, Ez(1)), "X(0) = F0 E_z(1): the family passes through the walk's crossing")

# ----------------------------------------------------------------------------------------------
# Part C: the points of the toric line at which the letter lift specializes to the letter
# ----------------------------------------------------------------------------------------------

print("== Part C: the letter-compatible points u = beta of the toric line, beta in mu_28")
compat = {}
okC = True
for b in (3, 5):
    k = KEXP[b]
    for s in range(7):
        c0 = zpow(4 * s)
        sols = []
        for j in range(28):
            beta = zpow(j)
            lhs = mul(c0, zpow(j * 2 ** k))
            rhs = aut(beta, SIG[b])
            if lhs == rhs:
                sols.append(j)
        compat[(b, s)] = sols
        expected = [(-4 * s) % 28] if b == 3 else [(20 * s) % 28]
        if sols != expected:
            okC = False
            print("   ", b, s, sols, expected)
check(okC, "for b = 3: beta = c0^-1; for b = 5: beta = c0^5; one nonzero point for each c0 in mu_7 (beta = 1 iff c0 = 1)")

# ----------------------------------------------------------------------------------------------
# Part D: the leg of the fibre at the nonzero compatible points
# ----------------------------------------------------------------------------------------------

print("== Part D: the leg section pi - beta at the compatible points")
lam1 = sub(PI, ONE)
check(lam1 == I_, "beta = 1: pi - 1 = i, a unit: the fibre has no leg")
norms = set()
for j in range(1, 7):
    nb = norm_to_Q(sub(PI, zpow(4 * j)))
    norms.add(int(nb))
check(norms == {113} and sp.isprime(113), "beta = zeta_7^j (j = 1..6): N_K/Q(pi - beta) = 113, a prime: one leg at a degree-one place over 113, none over 2")
phi7pi = el({})
for e in range(7):
    p_ = ONE
    for _ in range(e):
        p_ = mul(p_, PI)
    phi7pi = add(phi7pi, p_)
check(phi7pi == el({0: -8, 7: -7}), "Phi_7(1 + i) = -8 - 7i, whose norm 8^2 + 7^2 = 113 is the norm of pi - beta")
odd_ok = all(int(norm_to_Q(sub(PI, zpow(j)))) % 2 == 1 for j in range(28))
check(odd_ok, "for every beta in mu_28 the norm of pi - beta is odd: pi - beta = -beta mod pi, a unit at 2")

# ----------------------------------------------------------------------------------------------
# Part E: the step of the fibre and the hermitian form
# ----------------------------------------------------------------------------------------------

print("== Part E: the step of each fibre; a preserved hermitian form needs a conjugation-fixed trace")


def step(signs, m, b, beta_exp, c=None):
    """V = prod_j sigma_b^j(X(beta)), X = (lambda X)/lambda, lambda = pi - beta (or pi for beta = None)"""
    lam = PI if beta_exp is None else sub(PI, zpow(beta_exp))
    LX = crossing_lift(signs, m, lam)
    cexp = SIG[b]
    P = [[ONE, ZERO], [ZERO, ONE]]
    Nl = ONE
    cur = LX
    curl = lam
    for _ in range(6):
        P = mm(P, cur)
        Nl = mul(Nl, curl)
        cur = maut(cur, cexp)
        curl = aut(curl, cexp)
    invN = inverse(Nl)
    V = [[mul(invN, x) for x in row] for row in P]
    return V


rows = []
ctrl_ok = True
fibre_conj_fixed = 0
fibre_total = 0
max_abs_tr = 0.0
for signs, _F in TURNS[:4]:
    for m in (1, 3, 5):
        for b in (3, 5):
            V0 = step(signs, m, b, None)
            t0 = tr(V0)
            if not (t0 == el({0: Fr(-5, 8)}) and iszero(sub(det(V0), ONE))):
                ctrl_ok = False
            for s in range(7):
                j = compat[(b, s)][0]
                V = step(signs, m, b, j)
                t = tr(V)
                fixed = (aut(t, CONJ) == t)
                fibre_total += 1
                fibre_conj_fixed += int(fixed)
                if not iszero(sub(det(V), ONE)):
                    ctrl_ok = False
                for e in EMB:
                    max_abs_tr = max(max_abs_tr, abs(embed(t, e)))
                rows.append((signs, m, b, s, fixed))
check(ctrl_ok, "control, beta = 0: the step of the walk has trace -5/8 and determinant 1 (4 turns x 3 momenta x 2 letters)")
print(f"   REPORT: of {fibre_total} compatible fibres beta != 0 (4 turns x 3 momenta x 2 letters x 7 values of c0), "
      f"{fibre_conj_fixed} have a step whose trace is fixed by complex conjugation")
for (sg, m_, b_, s_, fx) in rows:
    if fx:
        print("   conjugation-fixed trace at", sg, "m =", m_, "b =", b_, "c0 = zeta_7^%d" % s_)
print(f"   largest |trace| over all embeddings at the nonzero fibres: {max_abs_tr:.3f} (a second reading; the exact test is the line above)")
# the conjugation argument: for 2x2 V with det 1 preserving h (V* H V = H, H invertible hermitian),
# V^-1 = H^-1 V* H, so tr V^-1 = conj(tr V); and tr V^-1 = tr V when det V = 1.
x1, x2, x3, x4 = sp.symbols('x1:5')
Vs = sp.Matrix([[x1, x2], [x3, x4]])
check(sp.simplify((Vs.inv()).trace().subs(x4, (1 + x2 * x3) / x1) - (x1 + (1 + x2 * x3) / x1)) == 0,
      "a 2x2 matrix of determinant 1 has tr V^-1 = tr V (the identity used for the conjugation test)")

# ----------------------------------------------------------------------------------------------
# Part F: Teichmueller elements are points of the toric line with psi_2(u) = u^2
# ----------------------------------------------------------------------------------------------

print("== Part F: [a] in W(Z[a]): F[a] = [a]^2 (ghost coordinates)")
a = sp.symbols('a')
n = 6
ghost_teich = [a ** (2 ** k) for k in range(n + 1)]
F_ghost = ghost_teich[1:]  # w_k(F x) = w_(k+1)(x)
sq_ghost = [g ** 2 for g in ghost_teich[:-1]]
check(all(sp.expand(x - y) == 0 for x, y in zip(F_ghost, sq_ghost)), "w_k(F[a]) = a^(2^(k+1)) = w_k([a]^2) for k < 6: u -> [a] respects psi_2(u) = u^2")

print()
print("FAILS:", len(FAILS))
sys.exit(1 if FAILS else 0)
