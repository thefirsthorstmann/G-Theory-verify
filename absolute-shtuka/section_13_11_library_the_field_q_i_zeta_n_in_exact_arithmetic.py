"""section_13_11_library_the_field_q_i_zeta_n_in_exact_arithmetic (28 December 2026): exact arithmetic in K = Q(i)(zeta_N).

An element of K is a tuple of phi(N) Gaussian rationals (re, im) of Fractions, the coefficients of zeta^j,
reduced modulo the cyclotomic polynomial Phi_N.  sigma_e: zeta -> zeta^e, i fixed.  conj: zeta -> zeta^-1, i -> -i.

Module of the programs of Propositions 13.11.17b, 13.11.17e, 13.11.17f and 13.11.17n and of Theorems 13.11.17i, 13.11.17m and 13.11.17u.
"""
from fractions import Fraction as Fr

def gmul(a, b): return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])
def gadd(a, b): return (a[0]+b[0], a[1]+b[1])
def gsub(a, b): return (a[0]-b[0], a[1]-b[1])
def gneg(a): return (-a[0], -a[1])
def gconj(a): return (a[0], -a[1])
def ginv(a):
    n = a[0]*a[0] + a[1]*a[1]
    return (a[0]/n, -a[1]/n)
G0, G1, GI = (Fr(0), Fr(0)), (Fr(1), Fr(0)), (Fr(0), Fr(1))

def v2(q):
    q = Fr(q); n, d, v = q.numerator, q.denominator, 0
    if n == 0: return None
    while n % 2 == 0: n //= 2; v += 1
    while d % 2 == 0: d //= 2; v -= 1
    return v

def vpi(a):
    """valuation at pi = 1 + i of a Gaussian rational: v_2 of its norm."""
    if a == G0: return None
    return v2(a[0]*a[0] + a[1]*a[1])

def cyclo(N):
    """coefficients (low to high) of Phi_N over Z, for N = 7 or 9."""
    if N == 7: return [1]*7
    if N == 9: return [1, 0, 0, 1, 0, 0, 1]
    raise ValueError

class K:
    def __init__(s, N):
        s.N = N; s.phi = cyclo(N); s.d = len(s.phi) - 1
    def el(s, coeffs):
        out = [G0]*s.d
        for j, c in enumerate(coeffs): out = s.add(out, s.mono(j, c))
        return tuple(out)
    def zero(s): return tuple([G0]*s.d)
    def const(s, g): return tuple([g] + [G0]*(s.d - 1))
    def reduce(s, poly):
        poly = list(poly)
        for k in range(len(poly) - 1, s.d - 1, -1):
            c = poly[k]
            if c == G0: continue
            for j in range(s.d + 1):
                poly[k - s.d + j] = gsub(poly[k - s.d + j], gmul(c, (Fr(s.phi[j]), Fr(0))))
        return tuple((poly + [G0]*s.d)[:s.d])
    def mono(s, j, g=G1):
        j %= s.N
        p = [G0]*(j + 1); p[j] = g
        return s.reduce(p) if j >= s.d else tuple(p + [G0]*(s.d - len(p)))
    def add(s, a, b): return tuple(gadd(x, y) for x, y in zip(a, b))
    def sub(s, a, b): return tuple(gsub(x, y) for x, y in zip(a, b))
    def neg(s, a): return tuple(gneg(x) for x in a)
    def mul(s, a, b):
        p = [G0]*(2*s.d)
        for j, x in enumerate(a):
            if x == G0: continue
            for k, y in enumerate(b):
                if y == G0: continue
                p[j+k] = gadd(p[j+k], gmul(x, y))
        return s.reduce(p)
    def scal(s, g, a): return tuple(gmul(g, x) for x in a)
    def aut(s, a, e, conj_i=False):
        out = s.zero()
        for j, x in enumerate(a):
            if x == G0: continue
            out = s.add(out, s.mono(j*e, gconj(x) if conj_i else x))
        return out
    def sig(s, a, e): return s.aut(a, e)
    def conj(s, a): return s.aut(a, s.N - 1, True)
    def inv(s, a):
        # solve a * x = 1 by elimination on the multiplication matrix over Q(i)
        cols = [s.mul(a, s.mono(j)) for j in range(s.d)]
        M = [[cols[j][r] for j in range(s.d)] + [G1 if r == 0 else G0] for r in range(s.d)]
        n = s.d
        for c in range(n):
            p = next(r for r in range(c, n) if M[r][c] != G0)
            M[c], M[p] = M[p], M[c]
            iv = ginv(M[c][c]); M[c] = [gmul(iv, x) for x in M[c]]
            for r in range(n):
                if r != c and M[r][c] != G0:
                    f = M[r][c]; M[r] = [gsub(x, gmul(f, y)) for x, y in zip(M[r], M[c])]
        return tuple(M[r][n] for r in range(n))
    def is_unit_integral(s, a):
        """for a with all coefficients in Z_2[i]: is a a unit of Z_2[i][zeta] (valid when Phi_N is irreducible mod 2)."""
        # residue of x = p + q i in Z_2[i]/pi = F_2 is p + q modulo 2 (p, q have odd denominators)
        for x in a:
            assert x[0].denominator % 2 == 1 and x[1].denominator % 2 == 1, "not integral"
        return any((x[0].numerator + x[1].numerator) % 2 for x in a)

def mat_mul(F, A, B):
    return [[F.add(F.mul(A[r][0], B[0][c]), F.mul(A[r][1], B[1][c])) for c in range(2)] for r in range(2)]
def mat_add(F, A, B): return [[F.add(A[r][c], B[r][c]) for c in range(2)] for r in range(2)]
def mat_sub(F, A, B): return [[F.sub(A[r][c], B[r][c]) for c in range(2)] for r in range(2)]
def mat_star(F, A): return [[F.conj(A[c][r]) for c in range(2)] for r in range(2)]
def mat_map(A, f): return [[f(A[r][c]) for c in range(2)] for r in range(2)]
def mat_det(F, A): return F.sub(F.mul(A[0][0], A[1][1]), F.mul(A[0][1], A[1][0]))
def mat_inv(F, A):
    di = F.inv(mat_det(F, A))
    return [[F.mul(di, A[1][1]), F.neg(F.mul(di, A[0][1]))], [F.neg(F.mul(di, A[1][0])), F.mul(di, A[0][0])]]
def mat_eq(A, B): return all(A[r][c] == B[r][c] for r in range(2) for c in range(2))
