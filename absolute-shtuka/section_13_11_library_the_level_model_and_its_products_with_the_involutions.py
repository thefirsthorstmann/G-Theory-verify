"""section_13_11_library_the_level_model_and_its_products_with_the_involutions (28 December 2026): exact rings for the checks.

Lq: the field Q(i)(zeta_N)[w]/(w^2 - D), D rational, built on the copied library section_13_11_library_the_field_q_i_zeta_n_in_exact_arithmetic.K; c is complex
conjugation (zeta -> zeta^-1, i -> -i) and fixes w; sig_e is zeta -> zeta^e, fixing i and w.
Pair: the ring Lq x Lq, with one of two involutions: 'comp' (c on each factor; the idempotent (1, 0) is fixed by c)
or 'swap' ((x, y) -> (c(y), c(x)); the idempotent (1, 0) is exchanged with its complement).  Constants of Lq enter
a Pair diagonally, which commutes with both involutions.

Module of the programs of Theorems 13.11.17i, 13.11.17m and 13.11.17u and of Propositions 13.11.17l and 13.11.17n.
"""
from fractions import Fraction as Fr
from section_13_11_library_the_field_q_i_zeta_n_in_exact_arithmetic import K, G0, G1, GI

class Lq:
    def __init__(s, N, D):
        s.F = K(N); s.N = N; s.D = s.F.const((Fr(D), Fr(0)))
    def mk(s, a, b=None): return (a, b if b is not None else s.F.zero())
    def g(s, re, im=0): return s.mk(s.F.const((Fr(re), Fr(im))))
    def zeta(s, j=1): return s.mk(s.F.mono(j))
    def w(s): return s.mk(s.F.zero(), s.F.const(G1))
    def zero(s): return s.g(0)
    def one(s): return s.g(1)
    def add(s, x, y): return (s.F.add(x[0], y[0]), s.F.add(x[1], y[1]))
    def sub(s, x, y): return (s.F.sub(x[0], y[0]), s.F.sub(x[1], y[1]))
    def neg(s, x): return (s.F.neg(x[0]), s.F.neg(x[1]))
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

class Pair:
    def __init__(s, L, mode):
        s.L, s.mode = L, mode
    def emb(s, x): return (x, x)
    def mk(s, x, y): return (x, y)
    def zero(s): return s.emb(s.L.zero())
    def one(s): return s.emb(s.L.one())
    def add(s, a, b): return (s.L.add(a[0], b[0]), s.L.add(a[1], b[1]))
    def sub(s, a, b): return (s.L.sub(a[0], b[0]), s.L.sub(a[1], b[1]))
    def neg(s, a): return (s.L.neg(a[0]), s.L.neg(a[1]))
    def mul(s, a, b): return (s.L.mul(a[0], b[0]), s.L.mul(a[1], b[1]))
    def inv(s, a): return (s.L.inv(a[0]), s.L.inv(a[1]))
    def conj(s, a):
        if s.mode == 'comp': return (s.L.conj(a[0]), s.L.conj(a[1]))
        return (s.L.conj(a[1]), s.L.conj(a[0]))
    def sig(s, a, e): return (s.L.sig(a[0], e), s.L.sig(a[1], e))

# 2 x 2 matrices over any of these rings
def mm(R, A, B): return [[R.add(R.mul(A[r][0], B[0][c]), R.mul(A[r][1], B[1][c])) for c in range(2)] for r in range(2)]
def madd(R, A, B): return [[R.add(A[r][c], B[r][c]) for c in range(2)] for r in range(2)]
def msc(R, a, A): return [[R.mul(a, A[r][c]) for c in range(2)] for r in range(2)]
def mstar(R, A): return [[R.conj(A[c][r]) for c in range(2)] for r in range(2)]
def mconj(R, A): return [[R.conj(A[r][c]) for c in range(2)] for r in range(2)]
def mtr(A): return [[A[c][r] for c in range(2)] for r in range(2)]
def mdet(R, A): return R.sub(R.mul(A[0][0], A[1][1]), R.mul(A[0][1], A[1][0]))
def minv(R, A):
    di = R.inv(mdet(R, A))
    return [[R.mul(di, A[1][1]), R.neg(R.mul(di, A[0][1]))], [R.neg(R.mul(di, A[1][0])), R.mul(di, A[0][0])]]
def meq(A, B): return all(A[r][c] == B[r][c] for r in range(2) for c in range(2))
def mid(R): return [[R.one(), R.zero()], [R.zero(), R.one()]]
def mJ(R): return [[R.zero(), R.one()], [R.neg(R.one()), R.zero()]]
def mapm(A, f): return [[f(A[r][c]) for c in range(2)] for r in range(2)]
