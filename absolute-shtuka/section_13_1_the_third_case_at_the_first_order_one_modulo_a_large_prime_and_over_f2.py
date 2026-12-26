"""The third case of the line, by the first-order solution space at k = 1: the item of Remark 13.1.43 on the third
case over F_2, with a check over Q modulo a large prime (25 December 2026).  Restriction on s2 = 0: X0 = phi N0,
X0' = phi' N0, Y0 = y0 N0, Y0' = y0' N0 (neither twist I).  Unknowns: the s2-coefficients
x, x', y, y' (entries of degree <= D in s1).  The equations (L), (E1)-(E3) and the determinant
conditions of both twists at the order 1 are homogeneous linear; the program computes their
solution space modulo P (P = 2147483629 for Q; P = 2 for F_2, with the argument F2) and the dimension of its
non-separated part (x, x' not zero or y, y' not constant).
Over Q, Proposition 13.1.48 gives none when omega = phi' - s1 phi is not s1^2 (psi(kappa) - kappa),
and the paragraph after its proof some when omega = 0 (y = a N' + b N0, x' = 2 a phi N0).  Over F_2
the case is open (Remark 13.1.43).
(The polynomial and series functions are those of an earlier check of the same system, copied unchanged.)"""
import sys, random
import numpy as np

P = 2147483629  # prime, = 1 mod 4 ? checked below


def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True


# ---------- polynomials in s1 over GF(P): lists, index = degree ----------
def trim(a):
    while a and a[-1] % P == 0:
        a.pop()
    return a


def padd(a, b):
    n = max(len(a), len(b))
    return trim([((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % P for i in range(n)])


def pneg(a):
    return [(-x) % P for x in a]


def psub(a, b):
    return padd(a, pneg(b))


def pmul(a, b):
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % P
    return trim(r)


def pscal(c, a):
    return trim([(c * x) % P for x in a])


def ppsi(a):  # s1 -> s1^2
    if not a:
        return []
    r = [0] * (2 * len(a) - 1)
    for i, x in enumerate(a):
        r[2 * i] = x
    return trim(r)


S1 = [0, 1]
ONE = [1]

# ---------- 2x2 matrices of polys ----------
def M(a, b, c, d):
    return (trim(list(a)), trim(list(b)), trim(list(c)), trim(list(d)))


ZM = M([], [], [], [])
IM = M(ONE, [], [], ONE)
N0 = M([], ONE, [], [])


def madd(A, B):
    return tuple(padd(x, y) for x, y in zip(A, B))


def msub(A, B):
    return tuple(psub(x, y) for x, y in zip(A, B))


def mmul(A, B):
    a, b, c, d = A
    e, f, g, h = B
    return (padd(pmul(a, e), pmul(b, g)), padd(pmul(a, f), pmul(b, h)),
            padd(pmul(c, e), pmul(d, g)), padd(pmul(c, f), pmul(d, h)))


def mscal(p, A):
    return tuple(pmul(p, x) for x in A)


def mpsi(A):
    return tuple(ppsi(x) for x in A)


def mtr(A):
    return padd(A[0], A[3])


def mdet(A):
    return psub(pmul(A[0], A[3]), pmul(A[1], A[2]))


def mconst(e11, e12, e21, e22):
    return M([e11 % P] if e11 % P else [], [e12 % P] if e12 % P else [],
             [e21 % P] if e21 % P else [], [e22 % P] if e22 % P else [])


# ---------- series in s2 (lists of matrices, orders 0..K) ----------
def szero(K):
    return [ZM] * (K + 1)


def sadd(A, B):
    return [madd(x, y) for x, y in zip(A, B)]


def ssub(A, B):
    return [msub(x, y) for x, y in zip(A, B)]


def smul(A, B):
    K = len(A) - 1
    out = []
    for m in range(K + 1):
        acc = ZM
        for i in range(m + 1):
            if A[i] != ZM and B[m - i] != ZM:
                acc = madd(acc, mmul(A[i], B[m - i]))
        out.append(acc)
    return out


def spsi1(A):
    return [mpsi(x) for x in A]


def spsi2(A):
    K = len(A) - 1
    out = [ZM] * (K + 1)
    for j in range(K + 1):
        if 2 * j <= K:
            out[2 * j] = A[j]
    return out


def sdelta(A):  # multiply by delta = s2 - s1
    K = len(A) - 1
    out = []
    for m in range(K + 1):
        t = mscal(pneg(S1), A[m])
        if m >= 1:
            t = madd(t, A[m - 1])
        out.append(t)
    return out


def scalar_series_tr(A):
    return [mtr(x) for x in A]


def ser_scalar_mul(a, b):  # series of polys
    K = len(a) - 1
    out = []
    for m in range(K + 1):
        acc = []
        for i in range(m + 1):
            acc = padd(acc, pmul(a[i], b[m - i]))
        out.append(acc)
    return out


def sdet(A):
    # det of series matrix: a d - b c
    a = [x[0] for x in A]; b = [x[1] for x in A]; c = [x[2] for x in A]; d = [x[3] for x in A]
    ad = ser_scalar_mul(a, d); bc = ser_scalar_mul(b, c)
    return [psub(x, y) for x, y in zip(ad, bc)]


def residual(X, Xp, Y, Yp):
    """list of series of polys: entries of L, E1, E2, E3 and determinant conditions"""
    Xt, Xtp, Yt, Ytp = spsi2(X), spsi2(Xp), spsi1(Y), spsi1(Yp)
    D = ssub(Xt, X)
    D1 = ssub(Xtp, Xp)
    D2 = ssub(Ytp, Yp)
    L = ssub(D, ssub(Yt, Y))
    E1 = ssub(sadd(ssub(smul(X, Yt), smul(Y, Xt)), sdelta(D)), ssub(D1, D2))
    E2 = sadd(ssub(sadd(ssub(smul(X, Ytp), smul(Yp, Xt)), smul(Xp, Yt)), smul(Y, Xtp)), sdelta(sadd(D1, D2)))
    E3 = ssub(ssub(smul(Xp, Ytp), smul(Yp, Xtp)),
              sadd(sdelta(sdelta(D1)), sdelta(ssub(smul(Xp, Yt), smul(Y, Xtp)))))
    out = []
    for S in (L, E1, E2, E3):
        for e in range(4):
            out.append([m[e] for m in S])
    for (U, Up) in ((X, Xp), (Y, Yp)):
        trU, trUp = scalar_series_tr(U), scalar_series_tr(Up)
        out.append(trU)
        out.append([padd(x, y) for x, y in zip(trUp, sdet(U))])
        trUUp = scalar_series_tr(smul(U, Up))
        out.append([psub(x, y) for x, y in zip(ser_scalar_mul(trU, trUp), trUUp)])
        out.append(sdet(Up))
    return out


def flatten(res, orders, maxlen):
    v = []
    for ser in res:
        for m in orders:
            p = ser[m]
            assert len(p) <= maxlen, (len(p), maxlen)
            v += p + [0] * (maxlen - len(p))
    return v


def rank_mod_p(A):
    A = A.copy() % P
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i, c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), P - 2, P)
        A[r] = (A[r] * inv) % P
        nz = np.nonzero(A[:, c])[0]
        for i in nz:
            if i != r:
                A[i] = (A[i] - A[i, c] * A[r]) % P
        r += 1
        if r == rows:
            break
    return r



import sys


def rref_mod_p(A):
    A = A.copy() % P
    rows, cols = A.shape
    piv = []
    r = 0
    for c in range(cols):
        pr = None
        for i in range(r, rows):
            if A[i, c] != 0:
                pr = i
                break
        if pr is None:
            continue
        A[[r, pr]] = A[[pr, r]]
        inv = pow(int(A[r, c]), P - 2, P) if P > 2 else 1
        A[r] = (A[r] * inv) % P
        for i in np.nonzero(A[:, c])[0]:
            if i != r:
                A[i] = (A[i] - A[i, c] * A[r]) % P
        piv.append(c)
        r += 1
        if r == rows:
            break
    return A[:r], piv


def nullspace_mod_p(A):
    R, piv = rref_mod_p(A)
    n = A.shape[1]
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        v = np.zeros(n, dtype=np.int64)
        v[f] = 1
        for i, pc in enumerate(piv):
            v[pc] = (-R[i, f]) % P
        basis.append(v)
    return basis


def first_order_space(phi, phip, y0, y0p, D):
    K = 1
    X = szero(K); Xp = szero(K); Y = szero(K); Yp = szero(K)
    X[0] = mscal(phi, N0); Xp[0] = mscal(phip, N0)
    Y[0] = mscal([y0 % P] if y0 % P else [], N0); Yp[0] = mscal([y0p % P] if y0p % P else [], N0)
    unk = []
    for name in ('X', 'Xp', 'Y', 'Yp'):
        for e in range(4):
            for dd in range(D + 1):
                unk.append((name, e, dd))

    def build(vec):
        S = {'X': X, 'Xp': Xp, 'Y': Y, 'Yp': Yp}
        Sm = {nm: [list(map(list, mat)) for mat in S[nm]] for nm in S}
        for (nm, e, dd), val in vec:
            pl = Sm[nm][1][e]
            while len(pl) <= dd:
                pl.append(0)
            pl[dd] = (pl[dd] + val) % P
        conv = {nm: [tuple(trim(list(p)) for p in mat) for mat in Sm[nm]] for nm in Sm}
        return conv['X'], conv['Xp'], conv['Y'], conv['Yp']

    maxlen = 4 * D + 30
    b0 = flatten(residual(*build([])), [0, 1], maxlen)
    cols = []
    for u in unk:
        bu = flatten(residual(*build([(u, 1)])), [0, 1], maxlen)
        cols.append([(a - c) % P for a, c in zip(bu, b0)])
    A = np.array(cols, dtype=np.int64).T
    homogeneous = not any(v % P for v in b0)
    basis = nullspace_mod_p(A)
    # non-separated coordinates: all of x, x'; non-constant coefficients of y, y'
    nonsep_idx = [i for i, (nm, e, dd) in enumerate(unk) if nm in ('X', 'Xp') or dd >= 1]
    if basis:
        Bm = np.array(basis, dtype=np.int64)[:, nonsep_idx]
        r_nonsep = len(rref_mod_p(Bm.T)[1]) if Bm.size else 0
    else:
        r_nonsep = 0
    example = None
    for v in basis:
        if any(v[i] % P for i in nonsep_idx):
            example = {unk[i]: int(v[i]) for i in range(len(unk)) if v[i] % P}
            break
    return homogeneous, len(basis), r_nonsep, example


def main():
    global P
    if len(sys.argv) > 1 and sys.argv[1] == 'F2':
        P = 2
    cases_Q = [('omega = -s1 (phi = 1, phi\' = 0), y0 = 1, y0\' = 0', [1], [], 1, 0),
               ('omega = s1^3 (phi = s1, phi\' = s1^2 + s1^3), y0 = 0, y0\' = 1', [0, 1], [0, 0, 1, 1], 0, 1),
               ('omega = 3 s1^2 + s1^5 (phi = 1, phi\' = s1 + 3 s1^2 + s1^5), y0 = 2, y0\' = -1', [1], [0, 1, 3, 0, 0, 1], 2, -1),
               ('omega = 0 (phi = 2, phi\' = 2 s1), y0 = 1, y0\' = 1', [2], [0, 2], 1, 1),
               ('omega = s1^4 - s1^3 coboundary (phi = 1, phi\' = s1 - s1^3 + s1^4), y0 = 1, y0\' = 0', [1], [0, 1, 0, -1, 1], 1, 0)]
    cases_F2 = [('omega = s1 (phi = 1, phi\' = 0), y0 = 1, y0\' = 0', [1], [], 1, 0),
                ('omega = s1^3 (phi = s1, phi\' = s1^2 + s1^3), y0 = 0, y0\' = 1', [0, 1], [0, 0, 1, 1], 0, 1),
                ('omega = s1 + s1^2 (phi = 1, phi\' = s1^2), y0 = 1, y0\' = 1', [1], [0, 0, 1], 1, 1),
                ('omega = 0 (phi = 1, phi\' = s1), y0 = 1, y0\' = 1', [1], [0, 1], 1, 1)]
    cases = cases_F2 if P == 2 else cases_Q
    print('P =', P)
    for name, phi, phip, y0, y0p in cases:
        phi = [c % P for c in phi]; phip = [c % P for c in phip]
        hom, dim, dnon, ex = first_order_space(trim(phi), trim(phip), y0, y0p, 6)
        print(f'{name}: system homogeneous {hom}; solution space dimension {dim}; '
              f'dimension of its image in the non-separated coordinates {dnon}', flush=True)
        if ex:
            print('    a non-separated solution:', ex, flush=True)


if __name__ == '__main__':
    main()
