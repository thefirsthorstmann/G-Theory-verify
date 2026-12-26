#!/usr/bin/env python3
"""
section_13_1_the_third_case_over_f2_with_omega_outside_the_form.py

Over F2, in the third case of the line, when omega = phi' + s1 phi is not of the form s1^2 (psi1(kappa) + kappa), the
legs are separated (Proposition 13.1.49). This program checks exactly the identities its proof uses, and corroborates
the proposition on a box of 4,096 restrictions (25 December 2026).

Setting. R = F2[s1, s2], with psi1: s1 -> s1^2 and psi2: s2 -> s2^2. With a = (T - s1)^2 I + (T - s1) X + X' and
b = (T - s2)^2 I + (T - s2) Y + Y', the commutation of the partial twists A1 = a / (T - s1)^2 and A2 = b / (T - s2)^2
reads a psi1(b) = b psi2(a). On the line s2 = 0, X0 = phi N0, X0' = phi' N0, Y0 = y0 N0 and Y0' = y0' N0, with phi
and phi' in F2[s1] and y0 and y0' in F2. At the order k the coefficients are x, x', y = [[a, b], [c, d]] and
y' = [[p, q], [r, t]]. In Sections 1 to 3 the entries are independent symbols and so are their images under psi1,
written pa = psi1(a), ..., pt = psi1(t); every identity there therefore holds for entries of every degree. Section 4
works with polynomials over F2 stored as integers, bit i being the coefficient of s1^i.

Pinned, all exact:
 Section 1. The non-zero square-zero matrices over F2 are N0, N0^T and [[1, 1], [1, 1]], one orbit of GL2(F2). The
   restrictions are a0 = T^2 I + T B0 + A0, with B0 = phi N0 and A0 = s1^2 I + omega N0, and
   b0 = T^2 I + y0 T N0 + y0' N0. The coefficients of T^3, T^2, T and 1 of a0 psi1(T y + y') + a_k b0 - (T y + y') a0,
   with a_k = (T - s1) x + x', are the four equations of Remark 13.1.41 read in characteristic 2, and the coefficient
   of T^4 is zero. The twelve entries, four of x' + s1 x and four each of the third and fourth equations, hold as
   stated for y of any trace. For y of trace zero, each entry the proof uses has, under the hypotheses of its step,
   the form the proof states; the entries of the fourth equation and the lower left and upper left entries of the
   third do not involve d, and the two further entries used for y of any trace (the lower right and upper right
   entries of the third equation) have the forms stated for them. For constant y and y', x = 0 and x' = [B0, y]; with
   y = a I + b N0 and y' = p I + q N0 the system holds with x = x' = 0. The integer entries computed for Proposition
   13.1.48 and stated in section_13_1_the_third_case_of_the_line.py, Section 1, read modulo 2, are the entries used
   here.
 Section 2. For k = 1, 2, 3 and 4, with the coefficients of Y and Y' below the order k equal to alpha_j I + gamma_j N0
   and alpha'_j I + gamma'_j N0 (symbols), the coefficients of s2^0, ..., s2^(k-1) of a psi1(b) - b psi2(a) vanish,
   and the coefficient of s2^k equals a0 psi1(T y + y') + a_k b0 - (T y + y') a0, so that no coefficient below the
   order k enters it, along I or along N0.
 Section 3. With constant coefficients of any form below the order 4 (symbols), the coefficient of s2^j of
   a psi1(b) - b psi2(a), j = 1, 2, 3, is [a0, T Y_j + Y'_j + Y_(j-1)], with Y_0 = Y0. For constant Y and Z, the
   coefficients of T^2, T and 1 of [a0, T Y + Z] are phi [N0, Y], phi [N0, Z] + omega [N0, Y] and omega [N0, Z]. The
   centralizer of N0 in M2(F2) is the span of I and N0, whose elements commute with a0 and b0 and are fixed by psi1.
   At each of the 1,008 pairs (phi, phi') of degree at most four with omega non-zero, exactly 16 of the 256 pairs
   (Y, Z) of constant matrices over F2 give [a0, T Y + Z] = 0, those with Y and Z in the span of I and N0.
 Section 4. On F2[s1], psi1(kappa) = kappa^2 (every kappa of degree at most 10), and psi1(f) = f only for the
   constants 0 and 1 (every f of degree at most 12). For every omega of degree at most 12, the criterion recalled in the
   proposition (omega = s1^2 h, h without constant term, and for each odd m the sum of the coefficients of h at s1^m,
   s1^(2m), s1^(4m), ... zero) agrees with direct enumeration of the values s1^2 (kappa^2 + kappa); these values are
   divisible by s1^3, and s1^3 is not among them. The box: phi and phi' of degree at most four and (y0, y0') in F2^2,
   4,096 restrictions. Omega has the form at 128 of them (omega = 0 and omega = s1^4 + s1^3, each from 16 pairs
   (phi, phi')) and not at the other 3,968. Every restriction satisfies the equations and the determinant conditions
   at the order 0, and the equations of the order 1 are linear and homogeneous in its coefficients. At each of the
   3,968, every solution of the equations of the order 1 is separated (x = x' = 0, y and y' constant): with the
   determinant conditions at the order 1, with tr y = 0 alone, and with no determinant condition; for x, x', y and y'
   of degree at most 8, and for y and y' of degree at most 8 with x and x' of degree at most 24. The linear systems
   are built from the full product computed symbolically; they agree with a direct evaluation of
   a psi1(b) - b psi2(a) and of the determinant conditions on random data, and every basis vector of the solutions
   with the determinant conditions at the 3,968 solves the equations of the order 1 and the determinant conditions by
   direct evaluation. At the four restrictions over F2 of
   section_13_1_the_third_case_at_the_first_order_one_modulo_a_large_prime_and_over_f2.py and the three of
   section_13_1_the_third_case_over_f2_with_omega_a_coboundary.py, with entries of degree at most 6, the dimensions
   of the solution space and of its part that is not separated agree with the outputs of those programs: (4, 0) at
   each of the four; (5, 1), (4, 0) and (4, 0) at the three. At the 128 restrictions with omega of the form the
   dimensions are printed as data.

Run with plain python3 (sympy is needed; the program reads no file).

READING, open (may or may not be physics in terms of our current understanding): none is made here.
"""
import sys
import time
import random
import traceback
from collections import Counter
from sympy.polys.rings import ring
from sympy.polys.domains import GF, ZZ
import sympy

START = time.time()
CHECKS = 0
FAILURES = 0
ERRORS = 0


def say(text=''):
    print(text, flush=True)


def check(label, ok):
    global CHECKS, FAILURES
    CHECKS += 1
    ok = bool(ok)
    if not ok:
        FAILURES += 1
    say(('  ok    ' if ok else '  FAIL  ') + label)
    return ok


def stamp():
    say('  (%.1f s)' % (time.time() - START))


def guarded(section):
    global ERRORS
    try:
        section()
    except Exception:
        ERRORS += 1
        say('  ERROR  the section stopped here; traceback:')
        say(traceback.format_exc())
    stamp()


# ===================================================================================== the symbolic ring over GF(2)
Y_LETTERS = ['a', 'b', 'c', 'd']                        # y  = [[a, b], [c, d]]
YP_LETTERS = ['p', 'q', 'r', 't']                       # y' = [[p, q], [r, t]]
IMG = {v: 'p' + v for v in Y_LETTERS + YP_LETTERS}      # pa = psi1(a), ..., pt = psi1(t)
X_NAMES = ['x11', 'x12', 'x21', 'x22']
XP_NAMES = ['xp11', 'xp12', 'xp21', 'xp22']
ENT = ('11', '12', '21', '22')
LOWER = ['%s%d' % (s, j) for j in (1, 2, 3) for s in ('al', 'ga', 'alp', 'gap')]
GENERAL = ['%s%d_%s' % (s, j, e) for j in (1, 2, 3) for s in ('Yg', 'Ypg') for e in ENT]
YZ = ['%s_%s' % (s, e) for s in ('Ys', 'Zs') for e in ENT]
NAMES = (['T', 's1', 's2', 'phi', 'phip', 'y0', 'yp0'] + X_NAMES + XP_NAMES + Y_LETTERS + YP_LETTERS
         + [IMG[v] for v in Y_LETTERS + YP_LETTERS] + LOWER + GENERAL + YZ)
R, *_GENS = ring(NAMES, GF(2))
G = dict(zip(NAMES, _GENS))
RZ, *_GENSZ = ring(NAMES, ZZ)
GZ = dict(zip(NAMES, _GENSZ))
IDX = {n: i for i, n in enumerate(NAMES)}
ONE, ZERO = R.one, R.zero
I2 = (ONE, ZERO, ZERO, ONE)
N0 = (ZERO, ONE, ZERO, ZERO)
T, s1, s2 = G['T'], G['s1'], G['s2']
PHI, PHIP, Y0S, YP0S = G['phi'], G['phip'], G['y0'], G['yp0']


def mat(names):
    return tuple(G[n] for n in names)


def madd(*Ms):
    out = Ms[0]
    for Mx in Ms[1:]:
        out = tuple(u + v for u, v in zip(out, Mx))
    return out


def msub(A, B):
    return tuple(u - v for u, v in zip(A, B))


def mneg(A):
    return tuple(-u for u in A)


def mmul(A, B):
    a1, b1, c1, d1 = A
    e1, f1, g1, h1 = B
    return (a1 * e1 + b1 * g1, a1 * f1 + b1 * h1, c1 * e1 + d1 * g1, c1 * f1 + d1 * h1)


def msc(sc, A):
    return tuple(sc * u for u in A)


def comm(A, B):
    return msub(mmul(A, B), mmul(B, A))


def meq(A, B):
    return all(u == v for u, v in zip(A, B))


def mzero(A):
    return all(u == 0 for u in A)


def coeff(p, name, j):
    """the coefficient of name^j in p, as an element of the ring"""
    i = IDX[name]
    return R.from_dict({m[:i] + (0,) + m[i + 1:]: c for m, c in p.items() if m[i] == j})


def mco(A, name, j):
    return tuple(coeff(u, name, j) for u in A)


def trunc(p, K):
    """p modulo s2^(K+1)"""
    i = IDX['s2']
    return R.from_dict({m: c for m, c in p.items() if m[i] <= K})


def mtrunc(A, K):
    return tuple(trunc(u, K) for u in A)


def psi2(p, K):
    """psi2: s2 -> s2^2, modulo s2^(K+1)"""
    i = IDX['s2']
    return R.from_dict({m[:i] + (2 * m[i],) + m[i + 1:]: c for m, c in p.items() if 2 * m[i] <= K})


def mpsi2(A, K):
    return tuple(psi2(u, K) for u in A)


_PSI1_PAIRS = [(IDX[v], IDX[IMG[v]]) for v in Y_LETTERS + YP_LETTERS]
_PSI1_UNMODELLED = [IDX[n] for n in ['phi', 'phip'] + X_NAMES + XP_NAMES + [IMG[v] for v in Y_LETTERS + YP_LETTERS]]


def psi1(p):
    """psi1: s1 -> s1^2 on an element involving s1, T, s2, y0, y0', constants and the entries of y and y'; each entry
    goes to its image. phi, phi', the entries of x and x' and the images are given no image here, and an element that
    involves them is refused: b and its coefficients never involve them."""
    i1 = IDX['s1']
    out = {}
    for m, c in p.items():
        if any(m[i] for i in _PSI1_UNMODELLED):
            raise ValueError('psi1 is not modelled on this element')
        n = list(m)
        n[i1] = 2 * m[i1]
        for i, j in _PSI1_PAIRS:
            n[j] += n[i]
            n[i] = 0
        out[tuple(n)] = c
    if len(out) != len(p):
        raise ValueError('psi1: two monomials collided')
    return R.from_dict(out)


def mpsi1(A):
    return tuple(psi1(u) for u in A)


def subs(p, mapping):
    """simultaneous substitution of generators, given by name, by elements of the ring"""
    idx = [(IDX[n], v) for n, v in mapping.items()]
    out = R.zero
    for mon, c in p.items():
        base = list(mon)
        for i, _ in idx:
            base[i] = 0
        term = R.from_dict({tuple(base): c})
        for i, v in idx:
            if mon[i]:
                term = term * v ** mon[i]
        out = out + term
    return out


def msubs(A, mapping):
    return tuple(subs(u, mapping) for u in A)


def involves(p, names):
    ids = [IDX[n] for n in names]
    return any(m[i] for m in p.keys() for i in ids)


def restriction_objects():
    """the restrictions to the line s2 = 0, as the proposition writes them in characteristic 2"""
    X0, Xp0, Y0, Yp0 = msc(PHI, N0), msc(PHIP, N0), msc(Y0S, N0), msc(YP0S, N0)
    om = PHIP + s1 * PHI
    B0 = msc(PHI, N0)
    A0 = madd(msc(s1 ** 2, I2), msc(om, N0))
    a0 = madd(msc(T ** 2, I2), msc(T, B0), A0)
    b0 = madd(msc(T ** 2, I2), msc(Y0S * T, N0), msc(YP0S, N0))
    return dict(X0=X0, Xp0=Xp0, Y0=Y0, Yp0=Yp0, om=om, B0=B0, A0=A0, a0=a0, b0=b0)


def twist_product(X, Xp, Y, Yp, K):
    """a = (T - s1)^2 I + (T - s1) X + X', b = (T - s2)^2 I + (T - s2) Y + Y', and a psi1(b) - b psi2(a) modulo
    s2^(K+1), from the definitions"""
    a = mtrunc(madd(msc((T - s1) ** 2, I2), mmul(msc(T - s1, I2), X), Xp), K)
    b = mtrunc(madd(msc((T - s2) ** 2, I2), mmul(msc(T - s2, I2), Y), Yp), K)
    return a, b, mtrunc(msub(mmul(a, mpsi1(b)), mmul(b, mpsi2(a, K))), K)


def order_k_objects():
    """the expression of the coefficient of s2^k in the proof, and the four equations of Remark 13.1.41 with A0 and
    B0 as Proposition 13.1.34(b) defines them, all read in characteristic 2"""
    o = restriction_objects()
    x, xp, y, yp = mat(X_NAMES), mat(XP_NAMES), mat(Y_LETTERS), mat(YP_LETTERS)
    bk = madd(msc(T, y), yp)
    ak = madd(mmul(msc(T - s1, I2), x), xp)
    expr = msub(madd(mmul(o['a0'], mpsi1(bk)), mmul(ak, o['b0'])), mmul(bk, o['a0']))
    py, pyp = mpsi1(y), mpsi1(yp)
    B0z = msub(o['X0'], msc(2 * s1, I2))
    A0z = madd(msub(msc(s1 ** 2, I2), msc(s1, o['X0'])), o['Xp0'])
    xms = msub(xp, msc(s1, x))
    rem = [msub(x, msub(y, py)),
           madd(msub(madd(xms, mmul(B0z, py), pyp), madd(mmul(y, B0z), yp)), msc(Y0S, mmul(x, N0))),
           madd(msub(mmul(A0z, py), mmul(y, A0z)), msub(mmul(B0z, pyp), mmul(yp, B0z)),
                msc(Y0S, mmul(xms, N0)), msc(YP0S, mmul(x, N0))),
           madd(msub(mmul(A0z, pyp), mmul(yp, A0z)), msc(YP0S, mmul(xms, N0)))]
    o.update(x=x, xp=xp, y=y, yp=yp, py=py, pyp=pyp, expr=expr, rem=rem)
    return o


# ===================================================================== polynomials over F2 as integers (Sections 3, 4)
def pmul(u, v):
    """the product in F2[s1]; bit i is the coefficient of s1^i"""
    if not u or not v:
        return 0
    if v == 1:
        return u
    if u == 1:
        return v
    if u.bit_length() < v.bit_length():
        u, v = v, u
    r = 0
    while v:
        if v & 1:
            r ^= u
        u <<= 1
        v >>= 1
    return r


def spread(u):
    """psi1 on F2[s1]: the coefficient of s1^i moves to s1^(2i)"""
    r = 0
    i = 0
    while u:
        if u & 1:
            r |= 1 << (2 * i)
        u >>= 1
        i += 1
    return r


BZ, BI, BN0 = (0, 0, 0, 0), (1, 0, 0, 1), (0, 1, 0, 0)
S1 = 2                                                   # the polynomial s1


def bmul(A, B):
    a1, b1, c1, d1 = A
    e1, f1, g1, h1 = B
    return (pmul(a1, e1) ^ pmul(b1, g1), pmul(a1, f1) ^ pmul(b1, h1),
            pmul(c1, e1) ^ pmul(d1, g1), pmul(c1, f1) ^ pmul(d1, h1))


def badd(A, B):
    return (A[0] ^ B[0], A[1] ^ B[1], A[2] ^ B[2], A[3] ^ B[3])


def bsc(u, A):
    return (pmul(u, A[0]), pmul(u, A[1]), pmul(u, A[2]), pmul(u, A[3]))


def ts_add(*Ps):
    """sum of polynomials in s2 and T with 2 x 2 coefficients over F2[s1], stored as {(j, e): matrix}"""
    out = {}
    for P in Ps:
        for k, A in P.items():
            out[k] = badd(out[k], A) if k in out else A
    return {k: A for k, A in out.items() if A != BZ}


def ts_mul(P, Q, K):
    out = {}
    for (j1, e1), A in P.items():
        for (j2, e2), B in Q.items():
            if j1 + j2 > K:
                continue
            key = (j1 + j2, e1 + e2)
            C = bmul(A, B)
            out[key] = badd(out[key], C) if key in out else C
    return {k: A for k, A in out.items() if A != BZ}


def ts_psi1(P):
    return {k: tuple(spread(u) for u in A) for k, A in P.items()}


def ts_psi2(P, K):
    return {(2 * j, e): A for (j, e), A in P.items() if 2 * j <= K}


def ts_series(S):
    return {(j, 0): A for j, A in S.items() if A != BZ}


def direct_product(Xs, Xps, Ys, Yps, K):
    """a psi1(b) - b psi2(a) modulo s2^(K+1), from the definitions, for X, X', Y, Y' given as {j: matrix}"""
    L1 = {(0, 1): BI, (0, 0): bsc(S1, BI)}               # T - s1, which is T + s1 over F2
    L2 = {(0, 1): BI, (1, 0): BI}                         # T - s2
    a = ts_add(ts_mul(L1, L1, K), ts_mul(L1, ts_series(Xs), K), ts_series(Xps))
    b = ts_add(ts_mul(L2, L2, K), ts_mul(L2, ts_series(Ys), K), ts_series(Yps))
    return ts_add(ts_mul(a, ts_psi1(b), K), ts_mul(b, ts_psi2(a, K), K))


def ser_add(*fs):
    out = {}
    for f in fs:
        for j, u in f.items():
            out[j] = out.get(j, 0) ^ u
    return {j: u for j, u in out.items() if u}


def ser_mul(f, g, K):
    out = {}
    for j1, u in f.items():
        for j2, v in g.items():
            if j1 + j2 <= K:
                out[j1 + j2] = out.get(j1 + j2, 0) ^ pmul(u, v)
    return {j: u for j, u in out.items() if u}


def ser_entry(S, e):
    return {j: A[e] for j, A in S.items() if A[e]}


def ser_matmul(S, U, K):
    out = {}
    for j1, A in S.items():
        for j2, B in U.items():
            if j1 + j2 <= K:
                out[j1 + j2] = badd(out[j1 + j2], bmul(A, B)) if j1 + j2 in out else bmul(A, B)
    return {j: A for j, A in out.items() if A != BZ}


def direct_determinant_conditions(Xs, Xps, Ys, Yps, K):
    """tr U, tr U' + det U, tr U tr U' - tr(U U') and det U' for (U, U') = (X, X') and (Y, Y'), modulo s2^(K+1):
    A = I + U w + U' w^2 has determinant 1 exactly when all four vanish"""
    out = []
    for U, Up in ((Xs, Xps), (Ys, Yps)):
        trU = ser_add(ser_entry(U, 0), ser_entry(U, 3))
        trUp = ser_add(ser_entry(Up, 0), ser_entry(Up, 3))
        detU = ser_add(ser_mul(ser_entry(U, 0), ser_entry(U, 3), K), ser_mul(ser_entry(U, 1), ser_entry(U, 2), K))
        detUp = ser_add(ser_mul(ser_entry(Up, 0), ser_entry(Up, 3), K), ser_mul(ser_entry(Up, 1), ser_entry(Up, 2), K))
        UUp = ser_matmul(U, Up, K)
        trUUp = ser_add(ser_entry(UUp, 0), ser_entry(UUp, 3))
        out += [trU, ser_add(trUp, detU), ser_add(ser_mul(trU, trUp, K), trUUp), detUp]
    return out


def kernel_by_columns(cols):
    """a basis of {v : the XOR of cols[i] over the bits i of v is 0}, each v an integer"""
    basis = {}
    kernel = []
    for idx, v in enumerate(cols):
        tag = 1 << idx
        while v:
            h = v.bit_length() - 1
            if h in basis:
                bv, bt = basis[h]
                v ^= bv
                tag ^= bt
            else:
                basis[h] = (v, tag)
                break
        if not v:
            kernel.append(tag)
    return kernel


def rank_f2(vs):
    basis = {}
    r = 0
    for v in vs:
        while v:
            h = v.bit_length() - 1
            if h in basis:
                v ^= basis[h]
            else:
                basis[h] = v
                r += 1
                break
    return r


def combine(vectors, tag):
    out = 0
    i = 0
    while tag:
        if tag & 1:
            out ^= vectors[i]
        tag >>= 1
        i += 1
    return out


def sqzero_matrices_f2():
    mats = [(e11, e12, e21, e22) for e11 in (0, 1) for e12 in (0, 1) for e21 in (0, 1) for e22 in (0, 1)]
    return mats


# ============================================================================================== Section 1
def section1():
    say('Section 1. The normal form, the restrictions, the system of the order k and the twelve entries over F2.')
    mats = sqzero_matrices_f2()
    sq0 = [A for A in mats if A != BZ and bmul(A, A) == BZ]
    check('the non-zero square-zero 2 x 2 matrices over F2 are exactly N0, N0^T and [[1, 1], [1, 1]]',
          sorted(sq0) == sorted([(0, 1, 0, 0), (0, 0, 1, 0), (1, 1, 1, 1)]))
    GL = [A for A in mats if (A[0] * A[3] + A[1] * A[2]) % 2 == 1]
    inv = {A: next(B for B in GL if bmul(A, B) == BI) for A in GL}
    orbit = {bmul(bmul(g, BN0), inv[g]) for g in GL}
    check('GL2(F2) has 6 elements, and the conjugates of N0 under it are exactly these three matrices',
          len(GL) == 6 and orbit == set(sq0))

    o = restriction_objects()
    a_line = madd(msc((T - s1) ** 2, I2), mmul(msc(T - s1, I2), o['X0']), o['Xp0'])
    b_line = mco(madd(msc((T - s2) ** 2, I2), mmul(msc(T - s2, I2), o['Y0']), o['Yp0']), 's2', 0)
    check('in characteristic 2, (T - s1)^2 I + (T - s1) X0 + X0\' = T^2 I + T B0 + A0, with B0 = phi N0 and '
          'A0 = s1^2 I + omega N0, omega = phi\' + s1 phi', meq(a_line, o['a0']))
    check('the restriction of (T - s2)^2 I + (T - s2) Y + Y\' to s2 = 0 is b0 = T^2 I + y0 T N0 + y0\' N0',
          meq(b_line, o['b0']))
    check('these are A0 = s1^2 I - s1 X0 + X0\' and B0 = X0 - 2 s1 I of Proposition 13.1.34(b), read in '
          'characteristic 2',
          meq(o['B0'], msub(o['X0'], msc(2 * s1, I2)))
          and meq(o['A0'], madd(msub(msc(s1 ** 2, I2), msc(s1, o['X0'])), o['Xp0'])))

    k = order_k_objects()
    E = [mco(k['expr'], 'T', e) for e in range(5)]
    check('a0 psi1(T y + y\') + a_k b0 - (T y + y\') a0, a_k = (T - s1) x + x\': the coefficient of T^4 is zero',
          mzero(E[4]))
    check('its coefficients of T^3 and T^2 are the first two equations of Remark 13.1.41, read in characteristic 2',
          meq(E[3], k['rem'][0]) and meq(E[2], k['rem'][1]))
    check('its coefficients of T and 1 are the third and fourth equations of Remark 13.1.41, read in characteristic 2',
          meq(E[1], k['rem'][2]) and meq(E[0], k['rem'][3]))

    y, yp, py, pyp = k['y'], k['yp'], k['py'], k['pyp']
    xs = msub(y, py)
    xsub = dict(zip(X_NAMES, xs))
    F = msub(E[2], k['xp'])
    check('the coefficient of T^3 vanishes exactly when x = y + psi1(y), and that of T^2 is x\' plus terms free of x\'',
          mzero(msubs(E[3], xsub)) and not any(involves(u, XP_NAMES) for u in F)
          and meq(mco(msubs(E[3], {n: ZERO for n in X_NAMES}), 'T', 0), mneg(xs)))
    xp_sol = msubs(mneg(F), xsub)
    full = dict(xsub)
    full.update(zip(XP_NAMES, xp_sol))
    XPS = madd(xp_sol, msc(s1, xs))
    THIRD = msubs(E[1], full)
    FOURTH = msubs(E[0], full)
    check('with x and x\' so determined, the coefficients of T^3 and T^2 vanish',
          mzero(msubs(E[3], full)) and mzero(msubs(E[2], full)))
    g = G
    a_, b_, c_, d_ = y
    p_, q_, r_, t_ = yp
    pa, pb, pc, pd = py
    pp, pq, pr, pt = pyp
    om = o['om']
    ph, y0, yp0 = PHI, Y0S, YP0S
    expected = {
        'x\' + s1 x': (XPS, (pp + p_ + ph * pc, pq + q_ + ph * (pd + a_) + y0 * (a_ + pa), pr + r_,
                             pt + t_ + ph * c_ + y0 * (c_ + pc)),
                       ('psi(p) + p + phi psi(c)', 'psi(q) + q + phi (psi(d) + a) + y0 (a + psi(a))',
                        'psi(r) + r', 'psi(t) + t + phi c + y0 (c + psi(c))')),
        'fourth equation': (FOURTH, (s1 ** 2 * (pp + p_) + om * pr,
                                     s1 ** 2 * (pq + q_) + om * (pt + p_) + yp0 * (pp + p_ + ph * pc),
                                     s1 ** 2 * (pr + r_), s1 ** 2 * (pt + t_) + om * r_ + yp0 * (pr + r_)),
                            ('s1^2 (psi(p) + p) + omega psi(r)',
                             's1^2 (psi(q) + q) + omega (psi(t) + p) + y0\' (psi(p) + p + phi psi(c))',
                             's1^2 (psi(r) + r)', 's1^2 (psi(t) + t) + omega r + y0\' (psi(r) + r)')),
        'third equation': (THIRD, (ph * pr + s1 ** 2 * (pa + a_) + om * pc,
                                   ph * (pt + p_) + s1 ** 2 * (pb + b_) + om * (pd + a_) + y0 * (pp + p_ + ph * pc)
                                   + yp0 * (a_ + pa),
                                   s1 ** 2 * (pc + c_),
                                   ph * r_ + s1 ** 2 * (pd + d_) + om * c_ + y0 * (pr + r_) + yp0 * (c_ + pc)),
                           ('phi psi(r) + s1^2 (psi(a) + a) + omega psi(c)',
                            'phi (psi(t) + p) + s1^2 (psi(b) + b) + omega (psi(d) + a) + y0 (psi(p) + p + phi psi(c)) '
                            '+ y0\' (a + psi(a))',
                            's1^2 (psi(c) + c)',
                            'phi r + s1^2 (psi(d) + d) + omega c + y0 (psi(r) + r) + y0\' (c + psi(c))'))}
    where = ('upper left', 'upper right', 'lower left', 'lower right')
    say('  The twelve entries, for y = [[a, b], [c, d]] of any trace (psi = psi1; omega = phi\' + s1 phi):')
    for name, (got, want, text) in expected.items():
        for i in range(4):
            check('%s, %s: %s' % (name, where[i], text[i]), got[i] == want[i])

    # the entries in the order of the proof, y of trace zero
    tz = {'d': a_, 'pd': pa}
    TH, FO = msubs(THIRD, tz), msubs(FOURTH, tz)
    say('  The entries the proof uses, in its order, y = [[a, b], [c, a]] of trace zero:')
    check('the lower left entries of the fourth and third equations are s1^2 (psi(r) + r) and s1^2 (psi(c) + c)',
          FO[2] == s1 ** 2 * (pr + r_) and TH[2] == s1 ** 2 * (pc + c_))
    h2 = {'pr': r_, 'pc': c_}
    check('with r and c constant, the fourth equation has upper left entry s1^2 (psi(p) + p) + omega r and lower '
          'right entry s1^2 (psi(t) + t) + omega r',
          subs(FO[0], h2) == s1 ** 2 * (pp + p_) + om * r_ and subs(FO[3], h2) == s1 ** 2 * (pt + t_) + om * r_)
    h3 = {'r': ZERO, 'pr': ZERO, 'pc': c_, 'pp': p_, 'pt': t_}
    check('with r = 0 and c, p, t constant, the upper left entry of the third equation is s1^2 (psi(a) + a) + omega c',
          subs(TH[0], h3) == s1 ** 2 * (pa + a_) + om * c_)
    check('with r = 0 and c, p, t constant, the upper right entry of the fourth equation is '
          's1^2 (psi(q) + q) + omega (t + p) + y0\' phi c',
          subs(FO[1], h3) == s1 ** 2 * (pq + q_) + om * (t_ + p_) + yp0 * ph * c_)
    check('with r = 0 and c, p, t constant, the upper right entry of the third equation is s1^2 (psi(b) + b) + '
          'omega (psi(a) + a) + phi (t + p) + y0 phi c + y0\' (a + psi(a))',
          subs(TH[1], h3) == s1 ** 2 * (pb + b_) + om * (pa + a_) + ph * (t_ + p_) + y0 * ph * c_ + yp0 * (a_ + pa))
    h6 = {'r': ZERO, 'pr': ZERO, 'c': ZERO, 'pc': ZERO, 'pp': p_, 'pt': p_, 't': p_, 'pa': a_}
    check('with also c = 0, a constant and t = p, that entry is s1^2 (psi(b) + b)',
          subs(TH[1], h6) == s1 ** 2 * (pb + b_))
    check('the entries of the fourth equation, and the lower left and upper left entries of the third, do not involve '
          'd or psi(d), so the steps above hold for y of any trace',
          not any(involves(u, ['d', 'pd']) for u in FOURTH) and not involves(THIRD[0], ['d', 'pd'])
          and not involves(THIRD[2], ['d', 'pd']))
    say('  The two further entries of the steps for y of any trace:')
    h8 = {'r': ZERO, 'pr': ZERO, 'c': ZERO, 'pc': ZERO, 'pp': p_, 'pt': t_}
    check('with r = c = 0 and p, t constant, the lower right entry of the third equation is s1^2 (psi(d) + d)',
          subs(THIRD[3], h8) == s1 ** 2 * (pd + d_))
    h9 = {'r': ZERO, 'pr': ZERO, 'c': ZERO, 'pc': ZERO, 'pp': p_, 'pt': p_, 't': p_, 'pa': a_, 'pd': d_}
    check('with r = c = 0, a, d, p constant and t = p, the upper right entry of the third equation is '
          's1^2 (psi(b) + b) + omega (d + a)', subs(THIRD[1], h9) == s1 ** 2 * (pb + b_) + om * (d_ + a_))
    say('  The conclusion:')
    hc = {IMG[v]: g[v] for v in Y_LETTERS + YP_LETTERS}
    check('for constant y and y\' (every image equal to its entry), x = y + psi(y) = 0 and x\' = [B0, y]',
          mzero(msubs(xs, hc)) and meq(msubs(xp_sol, hc), comm(o['B0'], y)))
    h7 = {'c': ZERO, 'pc': ZERO, 'r': ZERO, 'pr': ZERO, 'd': a_, 'pd': a_, 'pa': a_, 'pb': b_, 'pp': p_, 'pq': q_,
          't': p_, 'pt': p_}
    zero_x = {n: ZERO for n in X_NAMES + XP_NAMES}
    check('for y = a I + b N0 and y\' = p I + q N0 constant: x = 0, x\' = 0, and the four equations hold with x = x\' = 0',
          mzero(msubs(xs, h7)) and mzero(msubs(xp_sol, h7))
          and all(mzero(msubs(msubs(E[e], zero_x), h7)) for e in range(5)))

    # the integer entries of section_13_1_the_third_case_of_the_line.py, Section 1, read modulo 2
    z = GZ
    omz = z['phip'] - z['s1'] * z['phi']
    ints = [
        ('lower left of T^0: s1^2 (psi(r) - r)', z['s1'] ** 2 * (z['pr'] - z['r']), FO[2]),
        ('lower left of T: s1^2 (psi(c) - c) - 2 s1 (psi(r) - r)',
         z['s1'] ** 2 * (z['pc'] - z['c']) - 2 * z['s1'] * (z['pr'] - z['r']), TH[2]),
        ('r, c constant, upper left of T^0: s1^2 (psi(p) - p) + omega r',
         z['s1'] ** 2 * (z['pp'] - z['p']) + omz * z['r'], subs(FO[0], h2)),
        ('r, c constant, lower right of T^0: s1^2 (psi(t) - t) - omega r',
         z['s1'] ** 2 * (z['pt'] - z['t']) - omz * z['r'], subs(FO[3], h2)),
        ('r = 0, c, p, t constant, upper right of T^0: s1^2 (psi(q) - q) + omega (t - p) - y0\' (2 s1 (a - psi(a)) '
         '+ phi c)', z['s1'] ** 2 * (z['pq'] - z['q']) + omz * (z['t'] - z['p'])
         - z['yp0'] * (2 * z['s1'] * (z['a'] - z['pa']) + z['phi'] * z['c']), subs(FO[1], h3)),
        ('upper left of T: s1^2 (psi(a) - a) + omega c', z['s1'] ** 2 * (z['pa'] - z['a']) + omz * z['c'],
         subs(TH[0], h3)),
        ('upper right of T: s1^2 (psi(b) - b) - omega (psi(a) + a) + phi (t - p) - 2 s1 (psi(q) - q) '
         '- y0 (2 s1 (a - psi(a)) + phi c) + y0\' (a - psi(a))',
         z['s1'] ** 2 * (z['pb'] - z['b']) - omz * (z['pa'] + z['a']) + z['phi'] * (z['t'] - z['p'])
         - 2 * z['s1'] * (z['pq'] - z['q']) - z['y0'] * (2 * z['s1'] * (z['a'] - z['pa']) + z['phi'] * z['c'])
         + z['yp0'] * (z['a'] - z['pa']), subs(TH[1], h3))]

    def mod2(pz):
        return R.from_dict({m: R.domain.convert(int(c) % 2) for m, c in pz.items() if int(c) % 2})
    check('the seven integer entries stated in section_13_1_the_third_case_of_the_line.py, Section 1, read modulo 2, '
          'are the entries above (y of trace zero, under the same hypotheses)',
          all(mod2(zi) == fi for _, zi, fi in ints))
    for text, zi, fi in ints:
        if mod2(zi) != fi:
            say('    differs: ' + text)


# ============================================================================================== Section 2
def section2():
    say('Section 2. The coefficient of s2^k of a psi1(b) - b psi2(a) from the full product, k = 1, 2, 3, 4, with the '
        'coefficients of Y and Y\' below the order k equal to alpha_j I + gamma_j N0 and alpha\'_j I + gamma\'_j N0.')
    k_obj = order_k_objects()
    x, xp, y, yp = k_obj['x'], k_obj['xp'], k_obj['y'], k_obj['yp']
    lower_syms = set(LOWER)
    for k in (1, 2, 3, 4):
        X = madd(k_obj['X0'], msc(s2 ** k, x))
        Xp = madd(k_obj['Xp0'], msc(s2 ** k, xp))
        Y, Yp = k_obj['Y0'], k_obj['Yp0']
        for j in range(1, k):
            Y = madd(Y, msc(s2 ** j, madd(msc(G['al%d' % j], I2), msc(G['ga%d' % j], N0))))
            Yp = madd(Yp, msc(s2 ** j, madd(msc(G['alp%d' % j], I2), msc(G['gap%d' % j], N0))))
        Y = madd(Y, msc(s2 ** k, y))
        Yp = madd(Yp, msc(s2 ** k, yp))
        a, b, D = twist_product(X, Xp, Y, Yp, k)
        check('k = %d: a and b restrict to a0 and b0 on s2 = 0, and the coefficients of s2^0, ..., s2^(k-1) of '
              'a psi1(b) - b psi2(a) vanish' % k,
              meq(mco(a, 's2', 0), k_obj['a0']) and meq(mco(b, 's2', 0), k_obj['b0'])
              and all(mzero(mco(D, 's2', j)) for j in range(k)))
        top = mco(D, 's2', k)
        check('k = %d: the coefficient of s2^k equals a0 psi1(T y + y\') + a_k b0 - (T y + y\') a0, and involves no '
              'coefficient below the order k' % k,
              meq(top, k_obj['expr']) and not any(involves(u, lower_syms) for u in top))


# ============================================================================================== Section 3
def section3():
    say('Section 3. The lower equations [a0, b_j].')
    o = restriction_objects()
    Yg = [o['Y0']] + [tuple(G['Yg%d_%s' % (j, e)] for e in ENT) for j in (1, 2, 3)]
    Ypg = [o['Yp0']] + [tuple(G['Ypg%d_%s' % (j, e)] for e in ENT) for j in (1, 2, 3)]
    Y = madd(*[msc(s2 ** j, Yg[j]) for j in range(4)])
    Yp = madd(*[msc(s2 ** j, Ypg[j]) for j in range(4)])
    a, b, D = twist_product(o['X0'], o['Xp0'], Y, Yp, 3)
    ok = mzero(mco(D, 's2', 0))
    for j in (1, 2, 3):
        ok = ok and meq(mco(D, 's2', j), comm(o['a0'], madd(msc(T, Yg[j]), Ypg[j], Yg[j - 1])))
    check('with X = X0, X\' = X0\' and constant coefficients of Y and Y\' of any form below the order 4, the '
          'coefficient of s2^j of a psi1(b) - b psi2(a) is [a0, T Y_j + Y\'_j + Y_(j-1)] for j = 1, 2, 3, with Y_0 = Y0',
          ok)
    Ys = tuple(G['Ys_%s' % e] for e in ENT)
    Zs = tuple(G['Zs_%s' % e] for e in ENT)
    C = comm(o['a0'], madd(msc(T, Ys), Zs))
    check('for constant Y and Z, [a0, T Y + Z] has no term in T^3 or T^4, and its coefficients of T^2, T and 1 are '
          'phi [N0, Y], phi [N0, Z] + omega [N0, Y] and omega [N0, Z]',
          mzero(mco(C, 'T', 4)) and mzero(mco(C, 'T', 3)) and meq(mco(C, 'T', 2), msc(PHI, comm(N0, Ys)))
          and meq(mco(C, 'T', 1), madd(msc(PHI, comm(N0, Zs)), msc(o['om'], comm(N0, Ys))))
          and meq(mco(C, 'T', 0), msc(o['om'], comm(N0, Zs))))
    mats = sqzero_matrices_f2()
    span = [(0, 0, 0, 0), (1, 0, 0, 1), (0, 1, 0, 0), (1, 1, 0, 1)]
    cent = [A for A in mats if bmul(A, BN0) == bmul(BN0, A)]
    check('the centralizer of N0 in M2(F2) is {0, I, N0, I + N0}, the span of I and N0', sorted(cent) == sorted(span))
    Mc = madd(msc(G['al1'], I2), msc(G['ga1'], N0))
    check('alpha I + gamma N0, alpha and gamma constant symbols (which psi1 fixes), commutes with a0 and with b0',
          mzero(comm(o['a0'], Mc)) and mzero(comm(o['b0'], Mc)) and meq(mpsi1(Mc), Mc))
    # exhaustive: every pair (phi, phi') of degree at most four, every pair (Y, Z) of constant matrices
    n_nonzero = 0
    bad = []
    zero_omega = Counter()
    for f in range(32):
        for fp in range(32):
            om = fp ^ (f << 1)
            L1 = {(0, 1): BI, (0, 0): bsc(S1, BI)}
            a0 = ts_add(ts_mul(L1, L1, 0), ts_mul(L1, {(0, 0): bsc(f, BN0)}, 0), {(0, 0): bsc(fp, BN0)})
            zeros = []
            for Yc in mats:
                for Zc in mats:
                    M = ts_add({(0, 1): Yc}, {(0, 0): Zc})
                    if not ts_add(ts_mul(a0, M, 0), ts_mul(M, a0, 0)):
                        zeros.append((Yc, Zc))
            if om:
                n_nonzero += 1
                if not (len(zeros) == 16 and all(Yc in span and Zc in span for Yc, Zc in zeros)):
                    bad.append((f, fp))
            else:
                zero_omega[len(zeros)] += 1
    check('at each of the %d pairs (phi, phi\') of degree at most four with omega != 0, exactly 16 of the 256 pairs '
          '(Y, Z) of constant matrices give [a0, T Y + Z] = 0, those with Y and Z in the span of I and N0' % n_nonzero,
          n_nonzero == 1008 and not bad)
    say('  data: at the 16 pairs with omega = 0, the number of such (Y, Z): %s'
        % ', '.join('%d at %d pairs' % (n, m) for n, m in sorted(zero_omega.items())))


# ============================================================================================== Section 4
UNK = X_NAMES + XP_NAMES + Y_LETTERS + YP_LETTERS
PARAMS = ['s1', 'phi', 'phip', 'y0', 'yp0']
W = 40                                                   # bits per slot of a column
NSLOT = 20                                               # 4 entries x 5 powers of T
NDET = 8


def linear_terms(p):
    """for p linear and homogeneous in the 16 unknown entries and their 8 images, with coefficients in s1, phi, phi',
    y0 and y0': {symbol: [(m, e_phi, e_phi', e_y0, e_y0'), ...]} and whether p has that form"""
    unk = [IDX[n] for n in UNK + [IMG[v] for v in Y_LETTERS + YP_LETTERS]]
    par = [IDX[n] for n in PARAMS]
    allowed = set(unk) | set(par)
    out = {}
    ok = True
    for mon in p.keys():
        if sum(mon[i] for i in unk) != 1 or any(e and i not in allowed for i, e in enumerate(mon)):
            ok = False
            continue
        u = next(NAMES[i] for i in unk if mon[i])
        out.setdefault(u, []).append(tuple(mon[i] for i in par))
    return ok, out


def evaluate_terms(terms, f, fp, e0, e0p):
    v = 0
    for (m, ef, efp, ey, eyp) in terms:
        if (ey and not e0) or (eyp and not e0p):
            continue
        u = 1
        for _ in range(ef):
            u = pmul(u, f)
        for _ in range(efp):
            u = pmul(u, fp)
        v ^= u << m
    return v


class Box:
    def __init__(self):
        o = restriction_objects()
        x, xp, y, yp = mat(X_NAMES), mat(XP_NAMES), mat(Y_LETTERS), mat(YP_LETTERS)
        X, Xp = madd(o['X0'], msc(s2, x)), madd(o['Xp0'], msc(s2, xp))
        Y, Yp = madd(o['Y0'], msc(s2, y)), madd(o['Yp0'], msc(s2, yp))
        _, _, D = twist_product(X, Xp, Y, Yp, 1)
        self.D0 = mco(D, 's2', 0)
        D1 = mco(D, 's2', 1)
        eqs = [coeff(D1[e], 'T', t) for t in range(5) for e in range(4)]     # slot 4 t + e

        def tr(A):
            return A[0] + A[3]

        def det(A):
            return A[0] * A[3] - A[1] * A[2]
        dets = []
        for U, Up in ((X, Xp), (Y, Yp)):
            dets += [tr(U), tr(Up) + det(U), tr(U) * tr(Up) - tr(mmul(U, Up)), det(Up)]
        dets = [trunc(e, 1) for e in dets]
        self.dets0 = [coeff(e, 's2', 0) for e in dets]
        dets1 = [coeff(e, 's2', 1) for e in dets]
        res = [linear_terms(e) for e in eqs]
        self.eq_linear = all(r[0] for r in res) and all(coeff(u, 'T', t) == 0 for u in D1 for t in range(5, 9))
        self.terms = [r[1] for r in res]
        resd = [linear_terms(e) for e in dets1]
        self.det_linear = all(r[0] for r in resd)
        self.dterms = [r[1] for r in resd]
        images = [IMG[v] for v in Y_LETTERS + YP_LETTERS]
        self.images_ok = (any(u in tm for tm in self.terms for u in images)
                          and not any(u in tm for tm in self.dterms for u in images))
        self.slotmask = [((1 << W) - 1) << (W * c) for c in range(NDET)]

    def evaluate(self, restr):
        """for each unknown entry U: the coefficients of U and of its image in the twenty equations, and of U in the
        eight determinant conditions, at the restriction, packed into slots of W bits"""
        f, fp, e0, e0p = restr
        pre = {}
        for U in UNK:
            P = Q = Pd = 0
            lp = lq = ld = 0
            for s in range(NSLOT):
                cu = evaluate_terms(self.terms[s].get(U, ()), f, fp, e0, e0p)
                P ^= cu << (W * s)
                lp = max(lp, cu.bit_length())
                if U in IMG:
                    cq = evaluate_terms(self.terms[s].get(IMG[U], ()), f, fp, e0, e0p)
                    Q ^= cq << (W * s)
                    lq = max(lq, cq.bit_length())
            for c in range(NDET):
                cd = evaluate_terms(self.dterms[c].get(U, ()), f, fp, e0, e0p)
                Pd ^= cd << (W * c)
                ld = max(ld, cd.bit_length())
            pre[U] = (P, Q, Pd, lp, lq, ld)
        return pre

    def columns(self, restr, bound, pre=None):
        """the columns of the linear system: one for each coefficient s1^i of each unknown entry, i up to its bound"""
        if pre is None:
            pre = self.evaluate(restr)
        cols, dcols, meta = [], [], []
        nsmask = 0
        for U in UNK:
            P, Q, Pd, lp, lq, ld = pre[U]
            Dm = bound[U]
            if (lp and lp + Dm > W) or (lq and lq + 2 * Dm > W) or (ld and ld + Dm > W):
                raise ValueError('a slot would overflow')
            for i in range(Dm + 1):
                if U in X_NAMES or U in XP_NAMES or i >= 1:
                    nsmask |= 1 << len(cols)
                cols.append((P << i) ^ (Q << (2 * i)))
                dcols.append(Pd << i)
                meta.append((U, i))
        return cols, dcols, meta, nsmask

    def solve(self, restr, bound, pre=None):
        """the solution spaces of the equations of the order 1: (c) alone, (b) with tr y = 0, (a) with the eight
        determinant conditions at the order 1; for each, (dimension, dimension of the image in the coordinates that
        are not separated) and a basis"""
        cols, dcols, meta, nsmask = self.columns(restr, bound, pre)
        K = kernel_by_columns(cols)
        out = {'c': (len(K), rank_f2([v & nsmask for v in K]))}
        vecs = {'c': K}
        dv = [combine(dcols, v) for v in K]
        for name, mask in (('b', self.slotmask[4]), ('a', sum(self.slotmask))):
            sub = kernel_by_columns([d & mask for d in dv])
            vs = [combine(K, s) for s in sub]
            out[name] = (len(vs), rank_f2([v & nsmask for v in vs]))
            vecs[name] = vs
        return out, vecs, meta, cols, dcols


def to_matrices(v, meta):
    ent = {U: 0 for U in UNK}
    i = 0
    while v:
        if v & 1:
            U, deg = meta[i]
            ent[U] ^= 1 << deg
        v >>= 1
        i += 1
    return tuple(tuple(ent[n] for n in names) for names in (X_NAMES, XP_NAMES, Y_LETTERS, YP_LETTERS))


def direct_order_one(restr, x, xp, y, yp):
    """the coefficients of s2^0 and s2^1 of a psi1(b) - b psi2(a) and of the determinant conditions, by direct
    evaluation, for the restriction restr and the coefficients x, x', y, y' of order 1"""
    f, fp, e0, e0p = restr

    def ser(c0, c1):
        return {j: A for j, A in ((0, c0), (1, c1)) if A != BZ}
    Xs, Xps = ser(bsc(f, BN0), x), ser(bsc(fp, BN0), xp)
    Ys, Yps = ser((0, e0, 0, 0), y), ser((0, e0p, 0, 0), yp)
    D = direct_product(Xs, Xps, Ys, Yps, 1)
    dets = direct_determinant_conditions(Xs, Xps, Ys, Yps, 1)
    flat0 = any(j == 0 for (j, e) in D) or any(d.get(0, 0) for d in dets)
    flat1 = 0
    for (j, e), A in D.items():
        if j == 1:
            if e > 4:
                raise ValueError('a power of T above 4')
            for ent in range(4):
                flat1 ^= A[ent] << (W * (4 * e + ent))
    dflat1 = 0
    for c, d in enumerate(dets):
        dflat1 ^= d.get(1, 0) << (W * c)
    return flat0, flat1, dflat1


def form_values(max_deg_kappa):
    return {pmul(4, spread(kp) ^ kp) for kp in range(1 << (max_deg_kappa + 1))}


def criterion(w):
    """omega = s1^2 h with h(0) = 0 and, for each odd m, the sum of the coefficients of h at s1^m, s1^(2m), ... zero"""
    if w & 3:
        return False
    h = w >> 2
    if h & 1:
        return False
    dg = h.bit_length() - 1
    for m0 in range(1, dg + 1, 2):
        s = 0
        m = m0
        while m <= dg:
            s ^= (h >> m) & 1
            m *= 2
        if s:
            return False
    return True


def section4():
    say('Section 4. The box: phi and phi\' of degree at most four and (y0, y0\') in F2^2, 4,096 restrictions.')
    t0 = time.time()
    check('on F2[s1], psi1(kappa) = kappa^2 for every kappa of degree at most 10',
          all(spread(kp) == pmul(kp, kp) for kp in range(1 << 11)))
    check('a polynomial f over F2 with psi1(f) = f is constant: among all f of degree at most 12 only 0 and 1 qualify '
          '(psi1 doubles the degree)', [fx for fx in range(1 << 13) if spread(fx) == fx] == [0, 1])
    FORM = form_values(5)
    check('for every omega of degree at most 12, the criterion recalled in the proposition holds exactly when omega is '
          's1^2 (kappa^2 + kappa) for some kappa (enumerated to degree 5, which reaches every such value of degree at '
          'most 12)', all(criterion(w) == (w in FORM) for w in range(1 << 13)))
    check('every value s1^2 (kappa^2 + kappa) is divisible by s1^3, every omega of degree at most 12 not divisible by '
          's1^3 lies outside the form, and so does s1^3',
          all(w & 7 == 0 for w in FORM) and all(w not in FORM for w in range(1 << 13) if w & 7) and 8 not in FORM)
    pairs = [(f, fp) for f in range(32) for fp in range(32)]
    by_omega = Counter(fp ^ (f << 1) for f, fp in pairs)
    inform = sorted({fp ^ (f << 1) for f, fp in pairs if (fp ^ (f << 1)) in FORM})
    restrictions = [(f, fp, e0, e0p) for (e0, e0p) in ((0, 0), (0, 1), (1, 0), (1, 1)) for f, fp in pairs]
    n_in = sum(1 for (f, fp, e0, e0p) in restrictions if (fp ^ (f << 1)) in FORM)
    check('of the 4,096 restrictions, omega has the form at %d and not at %d; the values of the form that occur are '
          'omega = 0 and omega = s1^4 + s1^3; each of the 64 values of omega (degree at most 5) arises from exactly '
          '16 pairs (phi, phi\')' % (n_in, len(restrictions) - n_in),
          len(restrictions) == 4096 and n_in == 128 and inform == [0, 24] and len(by_omega) == 64
          and set(by_omega.values()) == {16})

    box = Box()
    check('symbolically, the coefficient of s2^0 of a psi1(b) - b psi2(a) and the determinant conditions at the order 0 '
          'vanish for every phi, phi\', y0, y0\'', mzero(box.D0) and all(e == 0 for e in box.dets0))
    check('symbolically, the coefficients of s2^1 of a psi1(b) - b psi2(a) (powers of T from 0 to 4) and of the eight '
          'determinant conditions are linear and homogeneous in x, x\', y, y\' and the images of y and y\', with '
          'coefficients in s1, phi, phi\', y0, y0\'; the images of the entries of y and y\' enter the equations and '
          'not the determinant conditions',
          box.eq_linear and box.det_linear and box.images_ok)

    bound_A = {U: 8 for U in UNK}
    bound_B = {U: (24 if U in X_NAMES or U in XP_NAMES else 8) for U in UNK}
    bound_C = {U: 6 for U in UNK}

    # the machinery against direct evaluation, on random data
    rng = random.Random(20261225)
    agree = True
    for trial in range(300):
        restr = restrictions[rng.randrange(len(restrictions))]
        bound = bound_B if trial % 2 else bound_A
        cols, dcols, meta, nsmask = box.columns(restr, bound)
        v = rng.getrandbits(len(cols))
        flat0, flat1, dflat1 = direct_order_one(restr, *to_matrices(v, meta))
        if flat0 or combine(cols, v) != flat1 or combine(dcols, v) != dflat1:
            agree = False
    check('on 300 random restrictions and random coefficients of order 1 (both degree bounds), the linear systems agree '
          'with the direct evaluation of a psi1(b) - b psi2(a) and of the determinant conditions, coefficient by '
          'coefficient', agree)

    # the controls
    controls = [('omega = s1 (phi = 1, phi\' = 0), (y0, y0\') = (1, 0)', (1, 0, 1, 0), (4, 0)),
                ('omega = s1^3 (phi = s1, phi\' = s1^2 + s1^3), (0, 1)', (2, 12, 0, 1), (4, 0)),
                ('omega = s1 + s1^2 (phi = 1, phi\' = s1^2), (1, 1)', (1, 4, 1, 1), (4, 0)),
                ('omega = 0 (phi = 1, phi\' = s1), (1, 1)', (1, 2, 1, 1), (4, 0)),
                ('omega = s1^4 + s1^3 (phi = 1, phi\' = s1 + s1^3 + s1^4), (1, 0)', (1, 26, 1, 0), (5, 1)),
                ('omega = s1^4 + s1^3 (phi = 1, phi\' = s1 + s1^3 + s1^4), (0, 1)', (1, 26, 0, 1), (4, 0)),
                ('omega = s1^4 + s1^3 (phi = 1, phi\' = s1 + s1^3 + s1^4), (1, 1)', (1, 26, 1, 1), (4, 0))]
    got = []
    for text, restr, want in controls:
        res, _, _, _, _ = box.solve(restr, bound_C)
        got.append(res['a'])
        say('  control, entries of degree at most 6, with the determinant conditions: %s: dimension %d, not separated %d'
            % (text, res['a'][0], res['a'][1]))
    check('the seven controls give the dimensions (4, 0) four times, then (5, 1), (4, 0), (4, 0), as the outputs of '
          'the two programs cited for them', got == [want for _, _, want in controls])

    # the box
    stats = {name: {v: Counter() for v in 'abc'} for name in ('A', 'B')}
    data_in = {name: {} for name in ('A', 'B')}
    order0_ok = True
    nonsep_out = {name: {v: [] for v in 'abc'} for name in ('A', 'B')}
    direct_bad = []
    n_vectors = 0
    for restr in restrictions:
        f, fp, e0, e0p = restr
        om = fp ^ (f << 1)
        outside = om not in FORM
        flat0, flat1, dflat1 = direct_order_one(restr, BZ, BZ, BZ, BZ)
        if flat0 or flat1 or dflat1:
            order0_ok = False
        pre = box.evaluate(restr)
        for name, bound in (('A', bound_A), ('B', bound_B)):
            res, vecs, meta, cols, dcols = box.solve(restr, bound, pre)
            if outside:
                for v in 'abc':
                    stats[name][v][res[v]] += 1
                    if res[v][1]:
                        nonsep_out[name][v].append(restr)
                for vec in vecs['a']:
                    n_vectors += 1
                    g0, g1, gd = direct_order_one(restr, *to_matrices(vec, meta))
                    if g0 or g1 or gd:
                        direct_bad.append((name, restr))
            else:
                data_in[name][restr] = res
    say('  (%.1f s for the box)' % (time.time() - t0))
    check('at every one of the 4,096 restrictions, the coefficients of s2^0 of a psi1(b) - b psi2(a) and of the '
          'determinant conditions vanish, and so do those of s2^1 when the coefficients of order 1 are zero (direct '
          'evaluation)', order0_ok)
    labels = {'a': 'with the eight determinant conditions at the order 1',
              'b': 'with tr y = 0 alone', 'c': 'with no determinant condition'}
    blabel = {'A': 'x, x\', y, y\' of degree at most 8',
              'B': 'y, y\' of degree at most 8 and x, x\' of degree at most 24'}
    for name in ('A', 'B'):
        for v in 'abc':
            check('at each of the 3,968 restrictions with omega outside the form, %s, %s: every solution of the '
                  'equations of the order 1 is separated' % (blabel[name], labels[v]),
                  sum(stats[name][v].values()) == 3968 and not nonsep_out[name][v])
            say('    data: (dimension, not separated) and the number of restrictions: %s'
                % ', '.join('%s: %d' % (key, n) for key, n in sorted(stats[name][v].items())))
            for restr in nonsep_out[name][v][:10]:
                say('    a restriction with a solution that is not separated: phi = %s, phi\' = %s, (y0, y0\') = (%d, %d)'
                    % (bin(restr[0]), bin(restr[1]), restr[2], restr[3]))
    check('each of the %d basis vectors found at the 3,968 restrictions with the determinant conditions (both bounds) '
          'solves the equations of the order 1 and the determinant conditions by direct evaluation' % n_vectors,
          not direct_bad and n_vectors > 0)
    say('  data, the 128 restrictions with omega of the form, grouped by (omega, y0, y0\'): the counts of '
        '((dim, not separated) with the determinant conditions, with tr y = 0, with none) over the 16 pairs (phi, phi\'):')
    for name in ('A', 'B'):
        say('    %s:' % blabel[name])
        groups = {}
        for restr, res in sorted(data_in[name].items()):
            f, fp, e0, e0p = restr
            key = ('0' if (fp ^ (f << 1)) == 0 else 's1^4 + s1^3', e0, e0p)
            groups.setdefault(key, Counter())[(res['a'], res['b'], res['c'])] += 1
        for key in sorted(groups):
            say('      omega = %s, (y0, y0\') = (%d, %d): %s' % (key[0], key[1], key[2], '; '.join(
                '%s %s %s x %d' % (ra, rb, rc, n) for (ra, rb, rc), n in sorted(groups[key].items()))))


def main():
    say('section_13_1_the_third_case_over_f2_with_omega_outside_the_form.py: the exact check of Proposition 13.1.49.')
    say('python %s, sympy %s' % (sys.version.split()[0], sympy.__version__))
    for section in (section1, section2, section3, section4):
        guarded(section)
    say()
    say('%d checks, %d failed, %d sections stopped by an error; %.1f s' % (CHECKS, FAILURES, ERRORS, time.time() - START))
    sys.exit(0 if FAILURES == 0 and ERRORS == 0 else 1)


if __name__ == '__main__':
    main()
