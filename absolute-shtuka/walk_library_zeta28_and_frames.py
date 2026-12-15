"""Checks nothing by itself; it is the helper module of section_7_the_frame_classes_the_levels_to_400_and_the_weight.py, part of the programs of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

It provides arithmetic in Z[zeta_28] modulo the 28th cyclotomic polynomial, the 24 rotations of the cube as unit
quaternions with their classes, the letters exp(i pi m/N sigma) of the walk, and products of letters taken left to right.
It is imported, not run.
"""
import math, cmath, itertools
# Z[zeta_28] modulo Phi_28 = x^12 - x^10 + x^8 - x^6 + x^4 - x^2 + 1, so x^12 = -1 + x^2 - x^4 + x^6 - x^8 + x^10
R12 = [-1, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1, 0]
def red(p):
    p = list(p)
    for d in range(len(p) - 1, 11, -1):
        c = p[d]
        if c:
            p[d] = 0
            for i, r in enumerate(R12):
                if r: p[d - 12 + i] += c * r
    return (p + [0] * 12)[:12]
def mul(a, b):
    p = [0] * 23
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y: p[i + j] += x * y
    return red(p)
add = lambda a, b: [x + y for x, y in zip(a, b)]
sub = lambda a, b: [x - y for x, y in zip(a, b)]
neg = lambda a: [-x for x in a]
sc = lambda a, k: [k * x for x in a]
ONE, ZERO = [1] + [0] * 11, [0] * 12
X = [ONE]
for _ in range(27): X.append(red([0] + X[-1]))
assert X[14] == neg(ONE) and X[7] != ONE            # zeta_28^14 = -1: the modulus is right
def galois(a, k):                                   # zeta -> zeta^k
    out = ZERO
    for j, c in enumerate(a):
        if c: out = add(out, sc(X[(k * j) % 28], c))
    return out
def letter2(m, axis, s, N=7):                      # 2 exp(i s pi m/N sigma_axis), entries in Z[zeta_28]; N = 7 here
    assert N == 7
    mm = s * m; e, eb = X[(2 * mm) % 28], X[(-2 * mm) % 28]
    two_c, two_is = add(e, eb), sub(e, eb); two_s = neg(mul(X[7], two_is))
    if axis == 'z': return [[sc(e, 2), ZERO], [ZERO, sc(eb, 2)]]
    if axis == 'x': return [[two_c, two_is], [two_is, two_c]]
    return [[two_c, two_s], [neg(two_s), two_c]]
def mm2(A, B): return [[add(mul(A[i][0], B[0][j]), mul(A[i][1], B[1][j])) for j in range(2)] for i in range(2)]
def tr2(A, B): return add(add(mul(A[0][0], B[0][0]), mul(A[0][1], B[1][0])), add(mul(A[1][0], B[0][1]), mul(A[1][1], B[1][1])))

# the 24 rotations of the cube as unit quaternions a + i(b sx + c sy + d sz), one of each +- pair
def frames():
    qs, h, r = [], 0.5, 1 / math.sqrt(2)
    for p in range(4):
        for s in (1, -1):
            q = [0.0] * 4; q[p] = s; qs.append(q)
    for sg in itertools.product((1, -1), repeat=4): qs.append([h * x for x in sg])
    for p, q2 in itertools.combinations(range(4), 2):
        for s1, s2 in itertools.product((1, -1), repeat=2):
            q = [0.0] * 4; q[p] = s1 * r; q[q2] = s2 * r; qs.append(q)
    assert len(qs) == 48
    canon = []
    for q in qs:
        lead = next(x for x in q if abs(x) > 1e-12)
        if lead > 0: canon.append(q)
    assert len(canon) == 24
    return canon
def su2(q):
    a, b, c, d = q
    return [[complex(a, d), complex(c, b)], [complex(-c, b), complex(a, -d)]]
def cls(q):
    a, v = abs(q[0]), q[1:]
    nv = math.sqrt(sum(x * x for x in v))
    if nv < 1e-12: return 'commuting'
    nz = abs(v[2]) / nv; ang = 2 * math.acos(min(1.0, a))
    if abs(ang - 2 * math.pi / 3) < 1e-9: return 'third'
    if abs(nz - 1) < 1e-9: return 'commuting'
    if abs(ang - math.pi) < 1e-9: return 'half_perp' if nz < 1e-9 else 'half_45'
    if abs(ang - math.pi / 2) < 1e-9: return 'quarter_perp'
    raise ValueError(q)
def cmul(A, B): return [[A[i][0] * B[0][j] + A[i][1] * B[1][j] for j in range(2)] for i in range(2)]
def Lz(m, N): t = math.pi * m / N; return [[cmath.exp(1j * t), 0], [0, cmath.exp(-1j * t)]]
def momenta(N, b, a=1):
    r = [a * pow(b, k, N) % N for k in range(3)]
    assert all((a * pow(b, k + 3, N)) % N == (-x) % N for k, x in enumerate(r))
    return r + [-x for x in r]
def walk(F, N, b, a=1):
    U = [[1, 0], [0, 1]]; Fm = su2(F)
    for m in momenta(N, b, a): U = cmul(U, cmul(Fm, Lz(m, N)))
    return U
def axis_of(M):                                       # unsigned axis of an SU(2) element a + i(b sx + c sy + d sz)
    b, c, d = M[0][1].imag, M[0][1].real, M[0][0].imag   # M = [[a+id, c+ib], [-c+ib, a-id]]
    n = math.sqrt(b * b + c * c + d * d); v = (b / n, c / n, d / n)
    k = max(range(3), key=lambda i: abs(v[i])); s = 1 if v[k] > 0 else -1
    return tuple(round(s * x, 6) + 0.0 for x in v)
def conj(A, B):                                       # A B A^-1 for SU(2)
    Ai = [[A[1][1], -A[0][1]], [-A[1][0], A[0][0]]]
    return cmul(cmul(A, B), Ai)
