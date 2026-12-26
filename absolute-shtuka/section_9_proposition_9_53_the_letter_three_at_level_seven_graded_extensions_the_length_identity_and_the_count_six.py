#!/usr/bin/env python3
"""The letter 3 at level seven: graded Breuil-Kisin extensions over S_E, the length identity, and the count six
(25 December 2026).

The program checks rank 6 for the letter 3 on truncations: Lemma 9.51 (Part F), Lemma 9.52 (Part E), the numerical
inputs of the proof of Proposition 9.53 (Parts A, B, D and G), and the norms of the paragraph after Proposition 9.54
(Part C).

Builds on: section_9_proposition_9_36_the_group_of_lifts_where_the_letter_is_not_the_frobenius_at_two.py (the group of lifts for every letter; the letter 3 at levels 7 and 14 is z -> z^17, acting on u by
u -> u^4), section_9_proposition_9_44_the_letter_five_at_level_seven_carried_across_the_galois_algebra_isomorphism.py (the rings W(F_8), W(F_4), O_F, the cyclotomic ring of level 7 and the map Psi of Remark 9.40 (i)),
Remark 9.45, Lemmas 9.46 to 9.52 and Proposition 9.53.

What a truncation can and cannot check. The rank 6 of the crystalline summand I_3 is a statement about Galois
extensions; it is Bloch and Kato's count, and no truncation computes it. This program pins, exactly, every input of that
count that is a property of the model, and the Breuil-Kisin side of the proof on truncations: the ranks of the graded and
ungraded extension groups over S_E (Lemma 9.52), and the length identity of the quotient lemma (Lemma 9.51).

Models (all rings are taken modulo 2^64, far above every valuation that occurs):
  W3 = Z_2[x]/(x^3 + x + 1) = W(F_8), Frobenius F3 (Hensel); W2 = Z_2[w]/(w^2 + w + 1) = W(F_4); O_F = Z_2[i];
  O_+ = W3 (x) O_F with phi = F3 (x) 1;  O_K = W3 (x) W2 (x) O_F (K = F(zeta_9)) with Frob_K = F3 (x) Frob (x) 1;
  phi_q = Frob_K^2 (the Frobenius of S_E = O_K[[u]], with u -> u^4), tau_K = Frob_K^3; O_E = W2 (x) O_F.

Pinned, all exact for the model:
  A  phi_q = F3^2 (x) 1 (x) 1 has order 3 on O_K and is a ring automorphism; its fixed module is O_E, of rank 4 (the
     projector (1 + phi_q + phi_q^2)/3 has rank 4); Frob_K^3 = tau_K, which commutes with phi_q and acts on O_E as
     Frob (x) 1. Hence [K : E] = 12/4 = 3.
  B  In the cyclotomic ring O = Z_2[z]/Phi_28 of level 7: s_17 has order 6, fixes i = z^7 and exchanges the two
     idempotents; 13 * 25 = 17 and 17 * 13 = 25 modulo 28; the map Psi(a, b) = iota(a) + s_13(iota(b)) carries
     s~_3 = (phi^2 on both factors, then the exchange) to s_17.
  C  The norm for s~_3 equals the norm for s~_5 on random units of O_+ x O_+. The walk's norm c = -k^-2 lies in Z_2 with
     v_2(c - 1) = 1, v_2(c + 1) = 3 and v_2(c^2 - 1) = 4; so v_pi(c - 1) = 2 and v_pi(c^2 - 1) = 8.
  D  The group of lifts G_3 on the truncations M = 10 and 12, in the cyclotomic model (s_17) and in O_+ x O_+ (s~_3),
     with D = 4: equal lists; no divisor of valuation 1 at either truncation; 24 that grow: G_3 = O_F^12.
  E  Over S_E, with 2 x 2 matrices over O_K: the extensions of N(lambda P) by N(lambda N), Phi_N = [[0, a+], [a-, 0]],
     Phi_P = lambda^2 [[0, b+], [b-, 0]]. On constants the map X -> Phi_N phi_q(X) - X Phi_P is bijective (rank 48 modulo
     2). The graded part (X diagonal, Z antidiagonal) has the lists of G_3 each taken twice (G_3 (x) O_E = O_E^12); the
     part with the grading of N(lambda N) reversed (X antidiagonal) has 48 growing divisors and none of valuation 1
     (O_E^12); the whole group has the union of the two lists (O_E^24). det Phi_P = -lambda^4 b+ b- with b+ b- a unit.
  F  The length identity of Lemma 9.51: for submodules X of finite colength in N_0 (height 0),
     length(N_0 / S_E phi_0(X)) = 4 length(N_0 / X): for rank 2 modulo (2, u^n), n = 2, 3, and for rank 1 modulo
     (4, u^3), on random X. For X = m N_0 (m = (pi, u)): lengths 2 and 8, and E(u)^h u n_+ lies in S_E phi_0(X) = (pi, u^4) N_0 exactly
     when h >= 3; so m N_0 (x) L^m has height exactly m + 3, and the bound "height at most m" of Lemma 9.51 cannot be
     relaxed by 3 = q - 1.
  G  The count: dim_E H^1_f(K, U+) = [K : E] dim_E U+ = 3 * 2 = 6, with dim_E U = 2 * 2 = 4 and trace 0 for the
     involution on each piece, so dim U+ = dim U- = 2; dim_E H^1_f(K, U) = 12 = 6 + 6; through K'' the same count is
     [K'' : E] = 6 (24/4); rank G_3 - 6 = 6.

Section 10 flags: 24 arises as a module rank (2 * 12) and as a field degree ([K'' : Q_2] = 2 * 12); 72 = 64 + 8 is the
working precision of the square root; 7 is the level. None is read.

READING, open (may or may not be physics in terms of our current understanding): none is drawn here.
"""
import random
import time
from fractions import Fraction

import sympy as sp

T0 = time.time()
FAILS = []
KB = 64
MOD = 1 << KB


def check(cond, label):
    print(("PASS  " if cond else "FAIL  ") + label)
    if not cond:
        FAILS.append(label)


def v2(x):
    x %= MOD
    if x == 0:
        return KB
    k = 0
    while x % 2 == 0:
        x //= 2
        k += 1
    return k


# ------------------------------------ algebras given by structure constants (as in the program of Proposition 9.44)
def poly_table(coeffs):
    """Z_2[x]/(x^d + c_(d-1) x^(d-1) + ... + c_0), basis 1, x, ..., x^(d-1); coeffs = [c_0, ..., c_(d-1)]."""
    d = len(coeffs)

    def red(c):
        c = list(c) + [0] * max(0, 2 * d - 1 - len(c))
        for k in range(len(c) - 1, d - 1, -1):
            lead = c[k]
            if lead:
                c[k] = 0
                for m in range(d):
                    c[k - d + m] -= lead * coeffs[m]
        return [v % MOD for v in c[:d]]
    return [[red([0] * (a + b) + [1]) for b in range(d)] for a in range(d)]


def tensor_table(t1, t2):
    n1, n2 = len(t1), len(t2)
    n = n1 * n2
    T = [[None] * n for _ in range(n)]
    for a in range(n1):
        for b in range(n2):
            for c in range(n1):
                for d_ in range(n2):
                    p, q = t1[a][c], t2[b][d_]
                    v = [0] * n
                    for k in range(n1):
                        if p[k]:
                            for l in range(n2):
                                if q[l]:
                                    v[k * n2 + l] = (v[k * n2 + l] + p[k] * q[l]) % MOD
                    T[a * n2 + b][c * n2 + d_] = v
    return T


def prod_table(t1, t2):
    n1, n2 = len(t1), len(t2)
    n = n1 + n2
    T = [[[0] * n for _ in range(n)] for _ in range(n)]
    for a in range(n1):
        for b in range(n1):
            T[a][b] = list(t1[a][b]) + [0] * n2
    for a in range(n2):
        for b in range(n2):
            T[n1 + a][n1 + b] = [0] * n1 + list(t2[a][b])
    return T


def mul(t, a, b):
    n = len(t)
    out = [0] * n
    for i, x in enumerate(a):
        if x:
            row = t[i]
            for j, y in enumerate(b):
                if y:
                    xy = x * y
                    for k, cc in enumerate(row[j]):
                        if cc:
                            out[k] += xy * cc
    return [v % MOD for v in out]


def add(a, b):
    return [(x + y) % MOD for x, y in zip(a, b)]


def sub(a, b):
    return [(x - y) % MOD for x, y in zip(a, b)]


def scal(s, a):
    return [(s * x) % MOD for x in a]


def kron(u, v):
    n2 = len(v)
    out = [0] * (len(u) * n2)
    for k, x in enumerate(u):
        if x:
            for l, y in enumerate(v):
                if y:
                    out[k * n2 + l] = (x * y) % MOD
    return out


def basis(n, j):
    e = [0] * n
    e[j] = 1
    return e


def apply(imgs, a):
    n = len(imgs[0])
    out = [0] * n
    for j, x in enumerate(a):
        if x:
            for k, y in enumerate(imgs[j]):
                if y:
                    out[k] += x * y
    return [v % MOD for v in out]


def compose(A, B):
    """images of (A o B)(e_j)."""
    return [apply(A, B[j]) for j in range(len(B))]


def tensor_imgs(i1, i2):
    return [kron(u, v) for u in i1 for v in i2]


def ident_imgs(n):
    return [basis(n, j) for j in range(n)]


def mulmat(t, g):
    n = len(t)
    cols = [mul(t, g, basis(n, j)) for j in range(n)]
    return [[cols[j][r] for j in range(n)] for r in range(n)]


def imgmat(imgs):
    n = len(imgs)
    m = len(imgs[0])
    return [[imgs[j][r] for j in range(n)] for r in range(m)]


def matmul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m)) % MOD for j in range(p)] for i in range(n)]


def solve_mod(Mat, rhs):
    n = len(Mat)
    A = [list(Mat[r]) + [rhs[r]] for r in range(n)]
    for c in range(n):
        piv = next((r for r in range(c, n) if A[r][c] % 2), None)
        if piv is None:
            return None
        A[c], A[piv] = A[piv], A[c]
        iv = pow(A[c][c], -1, MOD)
        A[c] = [(x * iv) % MOD for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] % MOD:
                f = A[r][c]
                A[r] = [(x - f * y) % MOD for x, y in zip(A[r], A[c])]
    return [A[r][n] for r in range(n)]


def rank_mod2(Mat):
    M = [[x % 2 for x in row] for row in Mat]
    rows, cols = len(M), len(M[0])
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if M[i][c]), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(rows):
            if i != r and M[i][c]:
                M[i] = [(x + y) % 2 for x, y in zip(M[i], M[r])]
        r += 1
    return r


def inv(t, g, one):
    return solve_mod(mulmat(t, g), one)


def is_unit(t, g):
    return rank_mod2(mulmat(t, g)) == len(t)


def rand_vec(n, lo=-3, hi=3):
    return [random.randint(lo, hi) % MOD for _ in range(n)]


def norm6(t, sig, h, one):
    out, cur = one, h
    for _ in range(6):
        out = mul(t, out, cur)
        cur = apply(sig, cur)
    return out


def elem_divs(M):
    """2-adic elementary divisors (valuations) of a square integer matrix modulo 2^KB (as in the program of Proposition 9.36)."""
    A = [[x % MOD for x in row] for row in M]
    n = len(A)
    vals = []
    rows = list(range(n))
    cols = list(range(n))
    for step in range(n):
        best = None
        for ii in range(step, n):
            row = A[rows[ii]]
            for jj in range(step, n):
                x = row[cols[jj]]
                if x:
                    vv = v2(x)
                    if best is None or vv < best[0]:
                        best = (vv, ii, jj)
                        if vv == 0:
                            break
            if best is not None and best[0] == 0:
                break
        if best is None:
            vals.extend([KB] * (n - step))
            break
        vv, ii, jj = best
        rows[step], rows[ii] = rows[ii], rows[step]
        cols[step], cols[jj] = cols[jj], cols[step]
        pr = A[rows[step]]
        p = pr[cols[step]]
        w = p >> vv
        winv = pow(w, -1, MOD)
        vals.append(vv)
        for ii in range(step + 1, n):
            r_ = A[rows[ii]]
            a = r_[cols[step]]
            if a:
                f = ((a >> vv) * winv) % MOD
                for jj in range(step, n):
                    c_ = cols[jj]
                    if pr[c_]:
                        r_[c_] = (r_[c_] - f * pr[c_]) % MOD
    return vals


def T_big(d, mN, mP0, mP1, mP2, D, M):
    """T(x) = g_N s~(x) - lambda^2 g_P x on u A / u^(M+1) A, lambda = pi - u (as in the program of Proposition 9.36)."""
    big = [[0] * (d * M) for _ in range(d * M)]

    def put(k, j, B, sign):
        for r in range(d):
            rowB = B[r]
            row = big[(k - 1) * d + r]
            for c in range(d):
                if rowB[c]:
                    row[(j - 1) * d + c] = (row[(j - 1) * d + c] + sign * rowB[c]) % MOD
    for j in range(1, M + 1):
        if D * j <= M:
            put(D * j, j, mN, 1)
        put(j, j, mP0, -1)
        if j + 1 <= M:
            put(j + 1, j, mP1, 1)
        if j + 2 <= M:
            put(j + 2, j, mP2, -1)
    return big


def T_for(t, sig, pi, gP, gN, M, D):
    pi2 = mul(t, pi, pi)
    two_pi = scal(2, pi)
    mN = matmul(mulmat(t, gN), imgmat(sig))
    return T_big(len(t), mN, mulmat(t, mul(t, pi2, gP)), mulmat(t, mul(t, two_pi, gP)), mulmat(t, gP), D, M)


def lists_two_truncations(mk):
    """mk(M) -> square matrix; returns the positive valuations at M = 10 and 12."""
    out = {}
    for M in (10, 12):
        out[M] = sorted(x for x in elem_divs(mk(M)) if x > 0)
    return out


def summary(res):
    s10 = sum(1 for x in res[10] if x == 1)
    s12 = sum(1 for x in res[12] if x == 1)
    g10 = [x for x in res[10] if x > 1]
    g12 = [x for x in res[12] if x > 1]
    return s10, s12, len(g10), len(g12), sum(g10), sum(g12)


random.seed(20261225)
print("Lemmas 9.51 and 9.52 and Proposition 9.53: the letter 3 at level seven: graded extensions over S_E, the length identity, and the count six")
print()

# ---------------------------------------------------------------- A. the rings and phi_q
print("== A. the rings, phi_q = Frob_K^2 and the fixed ring O_E")
tW3 = poly_table([1, 1, 0])       # x^3 + x + 1
tW2 = poly_table([1, 1])          # w^2 + w + 1
tOF = poly_table([1, 0])          # i^2 + 1
one3 = basis(3, 0)
xg = basis(3, 1)
X = mul(tW3, xg, xg)
for _ in range(10):
    fX = add(add(mul(tW3, mul(tW3, X, X), X), X), one3)
    dfX = add(scal(3, mul(tW3, X, X)), one3)
    X = sub(X, mul(tW3, fX, inv(tW3, dfX, one3)))
fX = add(add(mul(tW3, mul(tW3, X, X), X), X), one3)
F3 = [one3, X, mul(tW3, X, X)]
Fr2 = [basis(2, 0), [MOD - 1, MOD - 1]]
id2, id3 = ident_imgs(2), ident_imgs(3)
check(all(v == 0 for v in fX) and compose(F3, compose(F3, F3)) == id3 and compose(Fr2, Fr2) == id2,
      "X is a root of x^3 + x + 1; the Frobenius F3 of W(F_8) has order 3 and that of W(F_4) has order 2")

t_Op = tensor_table(tW3, tOF)                       # O_+ : index a*2 + c
phi_p = tensor_imgs(F3, id2)
phi2_p = compose(phi_p, phi_p)
t_OK = tensor_table(tensor_table(tW3, tW2), tOF)    # O_K : index (a*2 + b)*2 + c
FrobK = tensor_imgs(tensor_imgs(F3, Fr2), id2)
phiq = compose(FrobK, FrobK)
tauK = tensor_imgs(tensor_imgs(id3, Fr2), id2)
id12 = ident_imgs(12)
one6, one12 = basis(6, 0), basis(12, 0)
ok_ring = True
for _ in range(5):
    x_, y_ = rand_vec(12), rand_vec(12)
    ok_ring &= apply(phiq, mul(t_OK, x_, y_)) == mul(t_OK, apply(phiq, x_), apply(phiq, y_))
check(phiq == tensor_imgs(tensor_imgs(compose(F3, F3), id2), id2) and compose(phiq, compose(phiq, phiq)) == id12
      and phiq != id12 and ok_ring,
      "phi_q = Frob_K^2 equals F3^2 (x) 1 (x) 1, has order 3 on O_K, and is multiplicative on five random pairs")
OE_idx = [(0 * 2 + b) * 2 + c for b in range(2) for c in range(2)]
fixes_OE = all(apply(phiq, basis(12, j)) == basis(12, j) for j in OE_idx)
Pmat = [[(a + b + c) % MOD for a, b, c in zip(r1, r2, r3)]
        for r1, r2, r3 in zip(imgmat(id12), imgmat(phiq), imgmat(compose(phiq, phiq)))]
rank_fixed = rank_mod2(Pmat)
check(fixes_OE and rank_fixed == 4,
      "phi_q fixes O_E = W(F_4)[i] inside O_K, and the projector (1 + phi_q + phi_q^2)/3 has rank %d: the fixed module "
      "is O_E, of rank 4" % rank_fixed)
tau_on_OE = all(apply(tauK, basis(12, (0 * 2 + b) * 2 + c)) == kron(kron(one3, apply(Fr2, basis(2, b))), basis(2, c))
                for b in range(2) for c in range(2))
check(compose(FrobK, compose(FrobK, FrobK)) == tauK and compose(tauK, phiq) == compose(phiq, tauK) and tau_on_OE,
      "Frob_K^3 = tau_K (the generator of Gal(K/K_+)); tau_K commutes with phi_q and acts on O_E as Frob (x) 1")
deg_K_E = Fraction(len(t_OK), rank_fixed)
check(deg_K_E == 3, "[K : E] = rank O_K / rank O_E = 12/4 = %s" % deg_K_E)
print("   time %.1f s" % (time.time() - T0))
print()

# ---------------------------------------------------------------- B. the cyclotomic ring and s_17
print("== B. the level-7 ring O = Z_2[z]/Phi_28 and the letter 3 (z -> z^17)")
Z = sp.symbols('z')
P28 = [int(cf) for cf in reversed(sp.Poly(sp.cyclotomic_poly(28, Z), Z).all_coeffs())]
tO = poly_table(P28[:12])
zp = [basis(12, 0)]
for k in range(1, 28):
    zp.append(mul(tO, zp[-1], basis(12, 1)))


def sig_imgs(e):
    return [zp[(e * j) % 28] for j in range(12)]


S9, S13, S17 = sig_imgs(9), sig_imgs(13), sig_imgs(17)
A6 = [1, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0]          # (z^3 + z + 1)^2 = z^6 + z^2 + 1 modulo 2
e_plus = None
for mask in range(2, 4096):
    e = [(mask >> j) & 1 for j in range(12)]
    if [x % 2 for x in mul(tO, e, e)] == e and not any(x % 2 for x in mul(tO, e, A6)):
        e_plus = e
        break
for _ in range(8):
    e2 = mul(tO, e_plus, e_plus)
    e_plus = sub(scal(3, e2), scal(2, mul(tO, e2, e_plus)))
e_minus = sub(one12, e_plus)
S17pow = [ident_imgs(12)]
for k in range(6):
    S17pow.append(compose(S17, S17pow[-1]))
check(S17pow[6] == ident_imgs(12) and all(S17pow[k] != ident_imgs(12) for k in range(1, 6))
      and apply(S17, basis(12, 7)) == basis(12, 7) and mul(tO, e_plus, e_plus) == e_plus
      and apply(S17, e_plus) == e_minus,
      "s_17 has order 6 on O, fixes i = z^7, and exchanges the idempotents e_+ and e_- of the two places over 2")
check((13 * 25) % 28 == 17 and (17 * 13) % 28 == 25 and (9 * 9) % 28 == 25,
      "in (Z/28)^x: 9^2 = 25, 13 * 25 = 17 and 17 * 13 = 25")


def inv_cyc(g):
    return solve_mod(mulmat(tO, g), one12)


r = mul(tO, e_plus, basis(12, 1))
for _ in range(12):
    r2 = mul(tO, r, r)
    f_r = add(add(mul(tO, r2, r), r), e_plus)
    df_r = add(scal(3, r2), e_plus)
    r = sub(r, mul(tO, mul(tO, f_r, inv_cyc(add(df_r, e_minus))), e_plus))
r2 = mul(tO, r, r)
iz7 = mul(tO, e_plus, basis(12, 7))
rpow = [e_plus, r, r2]
ipow = [e_plus, iz7]
iota_imgs = [mul(tO, rpow[a], ipow[c]) for a in range(3) for c in range(2)]
Xr = add(add(scal(X[0], e_plus), scal(X[1], r)), scal(X[2], r2))
check(apply(S9, r) == Xr and rank_mod2(imgmat(iota_imgs)) == 6,
      "iota: x -> r, i -> e_+ z^7 is an isomorphism W(F_8)[i] -> e_+O carrying F3 (x) 1 to s_9 (Remark 9.40 (i))")


def Psi(g):
    """O_+ x O_+ -> O: (a, b) -> iota(a) + s_13(iota(b))."""
    return add(apply(iota_imgs, g[:6]), apply(S13, apply(iota_imgs, g[6:])))


t_d = prod_table(t_Op, t_Op)
one_d = one6 + one6
sig3_d = [[0] * 6 + phi2_p[j] for j in range(6)] + [phi2_p[j] + [0] * 6 for j in range(6)]
sig5_d = [[0] * 6 + phi_p[j] for j in range(6)] + [phi_p[j] + [0] * 6 for j in range(6)]
ok_psi = True
for _ in range(5):
    g = rand_vec(12)
    ok_psi &= apply(S17, Psi(g)) == Psi(apply(sig3_d, g))
check(ok_psi, "Psi carries s~_3 = (phi^2 on both factors, then the exchange) to s_17, on five random pairs")
print("   time %.1f s" % (time.time() - T0))
print()

# ---------------------------------------------------------------- C. norms and the walk
print("== C. the norm for the letter 3 and the walk's value c")


def rand_unit_d():
    while True:
        g = rand_vec(12)
        if is_unit(t_Op, g[:6]) and is_unit(t_Op, g[6:]):
            return g


ok_norm = True
for _ in range(4):
    h_ = rand_unit_d()
    ok_norm &= norm6(t_d, sig3_d, h_, one_d) == norm6(t_d, sig5_d, h_, one_d)
check(ok_norm, "the norm h s~_3(h) ... s~_3^5(h) equals the norm for s~_5 on four random units of O_+ x O_+")


def sqrt2(a, nb=KB):
    x = 1
    for k in range(3, nb):
        if (x * x - a) % (1 << (k + 1)):
            x += 1 << (k - 1)
    return x % (1 << nb)


BIG = 1 << (KB + 8)
r0 = sqrt2((-231) % BIG, KB + 8)
rho = [q for q in (r0, (-r0) % BIG) if v2((-5 + q) % MOD) == 7][0]
kk = (((-5 + rho) % BIG) >> 7) % MOD
cN = (-pow(kk * kk, -1, MOD)) % MOD
vm, vp, vsq = v2(cN - 1), v2(cN + 1), v2(cN * cN - 1)
check(kk % 2 == 1 and vm == 1 and vp == 3 and vsq == 4,
      "the walk: k = nu/8 is odd, c = -k^-2 lies in Z_2 with v_2(c - 1) = %d, v_2(c + 1) = %d, v_2(c^2 - 1) = %d; so "
      "v_pi(c - 1) = %d and v_pi(c^2 - 1) = %d" % (vm, vp, vsq, 2 * vm, 2 * vsq))


def cube_root(cc):
    y = cc
    for _ in range(12):
        y = (y - (y * y * y - cc) * pow(3 * y * y, -1, MOD)) % MOD
    return y


ycub = cube_root(cN)
h0 = scal(ycub, one6) + one6
bb = rand_unit_d()
h = mul(t_d, mul(t_d, h0, apply(sig3_d, bb)), solve_mod(mulmat(t_d, bb), one_d))
gP = rand_unit_d()
gN = mul(t_d, h, gP)
check(norm6(t_d, sig3_d, h, one_d) == scal(cN, one_d),
      "h = (c^(1/3), 1) s~_3(b)/b has norm c for the letter 3; g_N = h g_P for a random unit g_P")
print("   time %.1f s" % (time.time() - T0))
print()

# ---------------------------------------------------------------- D. G_3 in two models
print("== D. the group of lifts G_3 on the truncations M = 10 and 12 (D = 4)")
pi_cyc = add(one12, basis(12, 7))
pi_p = add(one6, basis(6, 1))
pi_d = pi_p + pi_p
res_cyc = lists_two_truncations(lambda M: T_for(tO, S17, pi_cyc, Psi(gP), Psi(gN), M, 4))
res_d = lists_two_truncations(lambda M: T_for(t_d, sig3_d, pi_d, gP, gN, M, 4))
smd = summary(res_d)
check(res_cyc == res_d and smd[0] == smd[1] == 0 and smd[2] == smd[3] == 24 and smd[5] > smd[4],
      "letter 3: the cyclotomic model and O_+ x O_+ give equal lists; divisors of valuation 1 at M = 10, 12: %d, %d; "
      "growing: %d, %d (sums %d -> %d): G_3 = O_F^12" % smd)
print("   time %.1f s" % (time.time() - T0))
print()

# ---------------------------------------------------------------- E. the extension groups over S_E
print("== E. the extensions of N(lambda P) by N(lambda N) over S_E = O_K[[u]]: graded, reversed, and all")


def emb_Op_OK(v):
    out = [0] * 12
    for a in range(3):
        for c in range(2):
            out[(a * 2 + 0) * 2 + c] = v[a * 2 + c]
    return out


aP, aM = emb_Op_OK(gN[:6]), emb_Op_OK(gN[6:])
bP, bM = emb_Op_OK(gP[:6]), emb_Op_OK(gP[6:])
pi_K = add(one12, basis(12, 1))
pi2_K = mul(t_OK, pi_K, pi_K)
twopi_K = scal(2, pi_K)
NK = 12


def idx(r_, c_, k):
    return (r_ * 2 + c_) * NK + k


def entries(Xv):
    return [[Xv[idx(r_, c_, 0):idx(r_, c_, 0) + NK] for c_ in range(2)] for r_ in range(2)]


def flat(E):
    out = []
    for r_ in range(2):
        for c_ in range(2):
            out.extend(E[r_][c_])
    return out


def map_N(Xv):
    """X -> Phi_N phi_q(X), Phi_N = [[0, a+], [a-, 0]]."""
    E = entries(Xv)
    out = [[None, None], [None, None]]
    for c_ in range(2):
        out[0][c_] = mul(t_OK, aP, apply(phiq, E[1][c_]))
        out[1][c_] = mul(t_OK, aM, apply(phiq, E[0][c_]))
    return flat(out)


def map_B(Xv):
    """X -> X B, B = [[0, b+], [b-, 0]]."""
    E = entries(Xv)
    out = [[None, None], [None, None]]
    for r_ in range(2):
        out[r_][0] = mul(t_OK, E[r_][1], bM)
        out[r_][1] = mul(t_OK, E[r_][0], bP)
    return flat(out)


def scal_entries(s, Xv):
    E = entries(Xv)
    return flat([[mul(t_OK, s, E[r_][c_]) for c_ in range(2)] for r_ in range(2)])


def mat_of(f, n):
    cols = [f(basis(n, j)) for j in range(n)]
    return [[cols[j][r_] for j in range(n)] for r_ in range(n)]


mN48 = mat_of(map_N, 48)
mB48 = mat_of(map_B, 48)
mP0_48 = mat_of(lambda v: scal_entries(pi2_K, map_B(v)), 48)
mP1_48 = mat_of(lambda v: scal_entries(twopi_K, map_B(v)), 48)
DIAG = [idx(0, 0, k) for k in range(NK)] + [idx(1, 1, k) for k in range(NK)]
ANTI = [idx(0, 1, k) for k in range(NK)] + [idx(1, 0, k) for k in range(NK)]


def restrict(Mat, rows, cols):
    return [[Mat[r_][c_] for c_ in cols] for r_ in rows]


parity_ok = all(not any(restrict(Mm, DIAG, DIAG)[i]) and not any(restrict(Mm, ANTI, ANTI)[i])
                for Mm in (mN48, mB48) for i in range(24))
const = [[(a - b) % MOD for a, b in zip(ra, rb)] for ra, rb in zip(mN48, mP0_48)]
check(parity_ok and rank_mod2(const) == 48,
      "Phi_N phi_q and right multiplication by B exchange diagonal and antidiagonal matrices; on constants "
      "X -> Phi_N phi_q(X) - pi^2 X B has rank 48 modulo 2, so the truncated groups are the whole extension groups")
blocks = {}
for name, rows, cols in (("odd", ANTI, DIAG), ("even", DIAG, ANTI)):
    blocks[name] = [restrict(Mm, rows, cols) for Mm in (mN48, mP0_48, mP1_48, mB48)]
res_odd = lists_two_truncations(lambda M: T_big(24, *blocks["odd"], 4, M))
doubled = {M: sorted(res_d[M] * 2) for M in (10, 12)}
smo = summary(res_odd)
check(res_odd == doubled and smo[0] == smo[1] == 0 and smo[2] == smo[3] == 48,
      "graded extensions (X diagonal, Z antidiagonal): the lists of G_3 each taken twice; valuation 1 at M = 10, 12: "
      "%d, %d; growing: %d, %d (sums %d -> %d): G_3 (x) O_E = O_E^12" % smo)
print("   time %.1f s" % (time.time() - T0))
res_even = lists_two_truncations(lambda M: T_big(24, *blocks["even"], 4, M))
sme = summary(res_even)
check(sme[0] == sme[1] == 0 and sme[2] == sme[3] == 48 and sme[5] > sme[4],
      "extensions with the grading of N(lambda N) reversed (X antidiagonal, Z diagonal): valuation 1 at M = 10, 12: "
      "%d, %d; growing: %d, %d (sums %d -> %d): O_E^12" % sme)
print("   time %.1f s" % (time.time() - T0))
res_all = lists_two_truncations(lambda M: T_big(48, mN48, mP0_48, mP1_48, mB48, 4, M))
union = {M: sorted(res_odd[M] + res_even[M]) for M in (10, 12)}
sma = summary(res_all)
check(res_all == union,
      "all extensions (X in M_2(O_K)): the list is the union of the two lists; growing: %d, %d: O_E^24, the graded "
      "part a direct summand" % (sma[2], sma[3]))
detB = sub([0] * 12, mul(t_OK, bP, bM))
check(is_unit(t_OK, detB),
      "det Phi_P = lambda^4 det B with det B = -b+ b- a unit: Phi_P = E(u)^2 B, so N(lambda P) has height exactly 2")
print("   time %.1f s" % (time.time() - T0))
print()

# ---------------------------------------------------------------- F. the length identity of Lemma 9.51
print("== F. the length identity: length(N_0 / S_E phi_0(X)) = 4 length(N_0 / X)")


def poly_mul_OK(p, q, N):
    out = [[0] * 12 for _ in range(N)]
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            if i + j < N:
                out[i + j] = add(out[i + j], mul(t_OK, a, b))
    return out


def shifted_multiple(x, k, j, rk, N):
    """u^j e_k x truncated at u^N, for x = rk components, each a list of O_K coefficients."""
    y = []
    for comp in range(rk):
        col = [[0] * 12 for _ in range(N)]
        for jj, cv in enumerate(x[comp]):
            if jj + j < N:
                col[jj + j] = mul(t_OK, basis(12, k), cv)
        y.append(col)
    return y


def flat_elem(y):
    out = []
    for col in y:
        for cv in col:
            out.extend(cv)
    return out


def span_rows(gens, rk, N):
    rows = []
    for x in gens:
        for j in range(N):
            for k in range(12):
                rows.append(flat_elem(shifted_multiple(x, k, j, rk, N)))
    return rows


def rank_bits(rows):
    piv = {}
    rk_ = 0
    for row in rows:
        x = 0
        for t, val in enumerate(row):
            if val & 1:
                x |= 1 << t
        while x:
            p = x.bit_length() - 1
            if p in piv:
                x ^= piv[p]
            else:
                piv[p] = x
                rk_ += 1
                break
    return rk_


def coker_length_mod(rows, ncols, m):
    """Z_2-length of (Z/2^m)^ncols modulo the span of the rows."""
    Mm = 1 << m
    A = [[x % Mm for x in row] for row in rows]
    A = [row for row in A if any(row)]
    total = 0
    pivots = 0
    while A:
        best = None
        for ri, row in enumerate(A):
            for ci, x in enumerate(row):
                if x:
                    vv = v2(x)
                    if best is None or vv < best[0]:
                        best = (vv, ri, ci)
                        if vv == 0:
                            break
            if best is not None and best[0] == 0:
                break
        vv, ri, ci = best
        pr = A.pop(ri)
        winv = pow(pr[ci] >> vv, -1, Mm)
        total += vv
        pivots += 1
        newA = []
        for row in A:
            a = row[ci]
            if a:
                f = ((a >> vv) * winv) % Mm
                row = [(x - f * y) % Mm for x, y in zip(row, pr)]
            if any(row):
                newA.append(row)
        A = newA
    return total + m * (ncols - pivots)


def phi0(x, rk):
    """phi_0 on N_0: rank 2 graded, Phi_0 = [[0, b+], [b-, 0]]; rank 1, Phi_0 = b+."""
    def frob_poly(p):
        out = [[0] * 12 for _ in range(4 * len(p))]
        for j, cv in enumerate(p):
            out[4 * j] = apply(phiq, cv)
        return out
    if rk == 1:
        return [[mul(t_OK, bP, cv) for cv in frob_poly(x[0])]]
    return [[mul(t_OK, bP, cv) for cv in frob_poly(x[1])], [mul(t_OK, bM, cv) for cv in frob_poly(x[0])]]


def lengths(gens, rk, n, m):
    """(length N_0/X, length N_0/S_E phi_0(X)) for X = S_E gens + (2^m, u^n) N_0, over S_E (Z_2-length / 6)."""
    rows_x = span_rows(gens, rk, n)
    rows_f = span_rows([phi0(x, rk) for x in gens], rk, 4 * n)
    if m == 1:
        lx = rk * 12 * n - rank_bits(rows_x)
        lf = rk * 12 * 4 * n - rank_bits(rows_f)
    else:
        lx = coker_length_mod(rows_x, rk * 12 * n, m)
        lf = coker_length_mod(rows_f, rk * 12 * 4 * n, m)
    return Fraction(lx, 6), Fraction(lf, 6)


def rand_gen(rk, n, e_pi):
    x = []
    for comp in range(rk):
        col = [rand_vec(12) for _ in range(n)]
        lead = one12
        for _ in range(e_pi):
            lead = mul(t_OK, lead, pi_K)
        col[0] = mul(t_OK, lead, rand_vec(12))
        x.append(col)
    return x


trials = []
for (rk, n, m, reps) in ((2, 2, 1, 3), (2, 3, 1, 3), (1, 3, 2, 3)):
    for _ in range(reps):
        gens = [rand_gen(rk, n, random.choice((1, 2))), rand_gen(rk, n, random.choice((1, 2)))]
        lx, lf = lengths(gens, rk, n, m)
        trials.append((rk, n, m, lx, lf))
ok_len = all(lf == 4 * lx and lx > 0 and lx.denominator == 1 for (_, _, _, lx, lf) in trials)
check(ok_len, "on nine random X (rank 2 modulo (2, u^2) and (2, u^3), rank 1 modulo (4, u^3)): length(N_0/S_E phi_0(X)) "
      "= 4 length(N_0/X); the pairs: " + ", ".join("%s->%s" % (lx, lf) for (_, _, _, lx, lf) in trials))
zero12 = [0] * 12
mgens = [[[pi_K, zero12], [zero12, zero12]], [[zero12, zero12], [pi_K, zero12]],
         [[zero12, one12], [zero12, zero12]], [[zero12, zero12], [zero12, one12]]]
lx_m, lf_m = lengths(mgens, 2, 2, 1)
rows_mf = span_rows([phi0(x, 2) for x in mgens], 2, 8)
base_rank = rank_bits(rows_mf)
E_poly = [sub([0] * 12, pi_K), one12]
member = []
cur = [zero12, one12]                               # u
for hh in range(4):
    y = [list(cur) + [zero12] * (8 - len(cur)), [zero12] * 8]
    member.append(rank_bits(rows_mf + [flat_elem(y)]) == base_rank)
    cur = poly_mul_OK(cur, E_poly, 8)
check(lx_m == 2 and lf_m == 8 and member == [False, False, False, True],
      "X = m N_0: lengths %s and %s; E(u)^h u n_+ lies in S_E phi_0(X) = (pi, u^4) N_0 for h = 0, 1, 2, 3: %s; so "
      "m N_0 (x) L^m has height exactly m + 3" % (lx_m, lf_m, member))
print("   time %.1f s" % (time.time() - T0))
print()

# ---------------------------------------------------------------- G. the count
print("== G. the count six")
rank_N = {"lambda N": 2, "lambda P": 2}             # ranks over S_E of N(M) for M of rank one over A
dim_U = rank_N["lambda N"] * rank_N["lambda P"]
s_diag = [1, -1]                                    # s = e_+ - e_- in the basis (e_+ n, e_- n)
tr_s = sum(s_diag)
tr_sU = tr_s * tr_s
dim_Uplus = Fraction(dim_U + tr_sU, 2)
dim_Uminus = Fraction(dim_U - tr_sU, 2)
h1f_plus = deg_K_E * dim_Uplus
h1f_minus = deg_K_E * dim_Uminus
h1f_all = deg_K_E * dim_U
deg_Kpp_E = 2 * deg_K_E
via_Kpp = Fraction(2 * len(t_OK), rank_fixed)
rank_G3 = Fraction(smd[2], 2)
check(dim_U == 4 and tr_s == 0 and dim_Uplus == dim_Uminus == 2 and h1f_plus == 6 and h1f_minus == 6
      and h1f_all == 12 == h1f_plus + h1f_minus and deg_Kpp_E == 6 and via_Kpp == 6 and rank_G3 == 12
      and rank_G3 - h1f_plus == 6,
      "dim_E U = %d; trace of s on each piece %d, so dim U+ = dim U- = %s; dim_E H^1_f(K, U+) = [K : E] dim U+ = %s; "
      "dim_E H^1_f(K, U) = %s = %s + %s; [K'' : E] = %s and [K'' : Q_2]/[E : Q_2] = %s; rank_O_F G_3 = %s, and "
      "rank G_3 - 6 = %s" % (dim_U, tr_s, dim_Uplus, h1f_plus, h1f_all, h1f_plus, h1f_minus, deg_Kpp_E, via_Kpp,
                             rank_G3, rank_G3 - h1f_plus))
print()
print("FAILS %d" % len(FAILS))
for f in FAILS:
    print("  " + f)
print("time %.1f s" % (time.time() - T0))
