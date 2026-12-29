"""Exact arithmetic in K = Q(zeta_28)(w), w^2 = -231, and 2x2 matrices of Laurent polynomials over K (27 December 2026).  Shared by the two programs of this folder; nothing is imported from elsewhere.
An element of Q(zeta_28) is a tuple of 12 Fractions in the basis z^0..z^11, z = zeta_28, reduced modulo
Phi_28(z) = z^12 - z^10 + z^8 - z^6 + z^4 - z^2 + 1.  An element of K is a pair (a, b) meaning a + b w.
The letters sigma_t (t a unit modulo 28) act by z -> z^t and FIX w (Proposition 9.18', version 8)."""
from fractions import Fraction as Fr
from itertools import product
DEG = 12
def _reduce(c):                       # c: list of Fractions of any length, reduce mod Phi_28
    c = list(c)
    for k in range(len(c) - 1, DEG - 1, -1):
        t = c[k]
        if t:
            c[k] = 0
            for j, s in ((10, 1), (8, -1), (6, 1), (4, -1), (2, 1), (0, -1)):   # z^12 = z^10 - z^8 + ...
                c[k - 12 + j] += s * t
    c = c[:DEG] + [Fr(0)] * max(0, DEG - len(c))
    return tuple(Fr(x) for x in c)
ZERO_C = tuple([Fr(0)] * DEG)
def c_add(a, b): return tuple(x + y for x, y in zip(a, b))
def c_neg(a): return tuple(-x for x in a)
def c_mul(a, b):
    r = [Fr(0)] * (2 * DEG - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y: r[i + j] += x * y
    return _reduce(r)
def c_zpow(k):
    e = [Fr(0)] * 28; e[k % 28] = Fr(1); return _reduce(e)
ZPOW = [c_zpow(k) for k in range(28)]
def c_sigma(a, t):
    r = ZERO_C
    for j, x in enumerate(a):
        if x: r = c_add(r, tuple(x * y for y in ZPOW[(t * j) % 28]))
    return r
def c_rat(q): return tuple([Fr(q)] + [Fr(0)] * (DEG - 1))
I_C = ZPOW[7]                          # i = zeta_28^7
class K:
    __slots__ = ("a", "b")
    def __init__(s, a, b=ZERO_C): s.a, s.b = a, b
    def __add__(s, o): return K(c_add(s.a, o.a), c_add(s.b, o.b))
    def __neg__(s): return K(c_neg(s.a), c_neg(s.b))
    def __sub__(s, o): return s + (-o)
    def __mul__(s, o):
        return K(c_add(c_mul(s.a, o.a), tuple(-231 * x for x in c_mul(s.b, o.b))),
                 c_add(c_mul(s.a, o.b), c_mul(s.b, o.a)))
    def sigma(s, t): return K(c_sigma(s.a, t), c_sigma(s.b, t))
    def is_zero(s): return not any(s.a) and not any(s.b)
    def __eq__(s, o): return (s - o).is_zero()
def k_rat(q): return K(c_rat(q))
def k_z(k): return K(ZPOW[k % 28])
W = K(ZERO_C, c_rat(1))
KI = K(I_C)
PI = k_rat(1) + KI                     # pi = 1 + i (Definition 4.1; pi-bar = 1 - i, Proposition 9.24)
PI_INV = (k_rat(1) - KI) * k_rat(Fr(1, 2))
# ---- 2x2 matrices over K ----
def mm(P, Q): return [[P[r][0] * Q[0][c] + P[r][1] * Q[1][c] for c in range(2)] for r in range(2)]
def madd(P, Q): return [[P[r][c] + Q[r][c] for c in range(2)] for r in range(2)]
def msc(P, x): return [[x * P[r][c] for c in range(2)] for r in range(2)]
def msig(P, t): return [[P[r][c].sigma(t) for c in range(2)] for r in range(2)]
def meq(P, Q): return all(P[r][c] == Q[r][c] for r in range(2) for c in range(2))
def mdet(P): return P[0][0] * P[1][1] - P[0][1] * P[1][0]
def madj(P): return [[P[1][1], -P[0][1]], [-P[1][0], P[0][0]]]
def mtr(P): return P[0][0] + P[1][1]
ONE = [[k_rat(1), k_rat(0)], [k_rat(0), k_rat(1)]]
# ---- the walks: sixteen third-turn matrices (version 8, Section 6) and E_z(m) = diag(eta^-m, eta^m) ----
def frames():
    out = []
    for a0, a1, a2, a3 in product((1, -1), repeat=4):
        h = Fr(1, 2)
        out.append(((a0, a1, a2, a3), [[k_rat(h * a0) + KI * k_rat(h * a3), KI * k_rat(h * a1) + k_rat(h * a2)],
                                        [KI * k_rat(h * a1) - k_rat(h * a2), k_rat(h * a0) - KI * k_rat(h * a3)]]))
    return out
def Ez(m, eta_exp):                    # eta = zeta_28^eta_exp
    return [[k_z(-m * eta_exp), k_rat(0)], [k_rat(0), k_z(m * eta_exp)]]
# ---- Laurent polynomials in symbols L1, L2, L3 with coefficients in K: dict exponent-tuple -> K ----
def lp(d): return {k: v for k, v in d.items() if not v.is_zero()}
def lp_add(p, q):
    r = dict(p)
    for k, v in q.items(): r[k] = r[k] + v if k in r else v
    return lp(r)
def lp_mul(p, q):
    r = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = tuple(x + y for x, y in zip(k1, k2)); x = v1 * v2
            r[k] = r[k] + x if k in r else x
    return lp(r)
def lp_sig(p, t): return lp({k: v.sigma(t) for k, v in p.items()})
def lp_eq(p, q): return not lp_add(p, {k: -v for k, v in q.items()})
def lm_mul(P, Q): return [[lp_add(lp_mul(P[r][0], Q[0][c]), lp_mul(P[r][1], Q[1][c])) for c in range(2)] for r in range(2)]
def lm_eq(P, Q): return all(lp_eq(P[r][c], Q[r][c]) for r in range(2) for c in range(2))
def lm_sig(P, t): return [[lp_sig(P[r][c], t) for c in range(2)] for r in range(2)]
def lm_adj(P): return [[P[1][1], lp({k: -v for k, v in P[0][1].items()})], [lp({k: -v for k, v in P[1][0].items()}), P[0][0]]]
def lm_from(M, mono): return [[lp({mono: M[r][c]}) for c in range(2)] for r in range(2)]
def lm_add(P, Q): return [[lp_add(P[r][c], Q[r][c]) for c in range(2)] for r in range(2)]
