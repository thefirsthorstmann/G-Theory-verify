#!/usr/bin/env python3
"""The letter 5 at level seven carried across the Galois-algebra isomorphism, and the group of lifts over K
(25 December 2026).

The program carries the level-7 data across the Galois-algebra isomorphism of Remark 9.40 (iv) and computes the group
of lifts on truncations: Lemma 9.41 (Parts A and D), Remark 9.40 (i) (Part B), and the identifications of the proof of
Proposition 9.44 (Parts C and E).

Builds on: section_9_proposition_9_36_the_group_of_lifts_where_the_letter_is_not_the_frobenius_at_two.py (the group of lifts for every letter, Proposition 9.36; the cyclotomic ring O = Z_2[z]/Phi_28 with the
letter z -> z^5), section_9_proposition_9_39_the_saturation_criterion_the_formal_module_in_every_dimension_and_the_letter_at_level_seven.py (Proposition 9.39), and Remark 9.40.

Models (all rings are taken modulo 2^64, far above every valuation that occurs):
  W3 = Z_2[x]/(x^3 + x + 1) = W(F_8), Frobenius F3: x -> X, X the root of x^3 + x + 1 congruent to x^2 (Hensel);
  W2 = Z_2[w]/(w^2 + w + 1) = W(F_4), Frobenius w -> w^2 = -1 - w;   O_F = Z_2[i];
  O_+ = W3 (x) O_F = W(F_8)[i], with phi = F3 (x) 1 and u -> u^2;
  O_K = W3 (x) W2 (x) O_F = W(F_64)[i] (K = F(zeta_9)), with phi_K = F3 (x) Frob (x) 1, and tau_K = 1 (x) Frob (x) 1;
  O_F' = W2 (x) O_F = W(F_4)[i], with tau = Frob on W2.

Pinned, all exact for the model:
  A  X is a root of x^3 + x + 1 with X = x^2 modulo 2, and F3 has order 3. Phi^-1 = id (x) eps, with
     eps(a (x) b) = (ab, Frob(a) b), is a ring isomorphism O_K (x) O_F' -> (O_+ (x) W2) x (O_+ (x) W2); it carries
     phi_K (x) 1 to s~ (x) 1 = (phi on both factors, then the exchange of the factors), and tau_K (x) tau to 1 (x) tau.
  B  In O = Z_2[z]/Phi_28 (the ring at level 7 of the program of Proposition 9.36): the idempotents e_+, e_- of the
     two places over 2; s_5 exchanges them and s_9 fixes them; 5^2 = 9^2, 5^-1 = 17, 9^-1 = 25 and 5 * 25 = 13 in
     (Z/28)^x; the map (a, b) -> a + s_13(b) from e_+O x e_+O to O carries (s_9 on both factors, then the exchange) to
     s_5; and x -> r, i -> e_+ z^7, with r the root of x^3 + x + 1 in e_+O lifting e_+ z, is an isomorphism
     W3 (x) O_F -> e_+ O carrying F3 (x) 1 to s_9 (Remark 9.40 (i)).
  C  The walk's norm at level 7: c = -k^-2 with k = nu/8, nu = (-5 + rho)/16, rho^2 = -231, has v_pi(c - 1) = 2. For units
     g_P, g_N of O_+ x O_+ with N(g_N/g_P) = c, the norm of h' = Phi(h (x) 1) over (O_K (x) O_F', phi_K (x) 1) is c (x) 1;
     g''_N = i k^(-1/3) in O_F has N_K/F(g''_N) = c; Hilbert's Theorem 90 gives a unit b' with h' = (g''_N (x) 1) b'/phi(b');
     and T'_h(b' y) = b' (T_K (x) 1)(y) on truncations, with T'_h(y) = h' phi~(y) - lambda^2 y and
     T_K(y) = g''_N phi~(y) - lambda^2 y.
  D  psi: R(M) (x)_{S_+} S_K -> Phi_*(M (x) W(F_4)), m (x) x -> e_+m (x) x + e_-m (x) Frob(x), for a rank-one module M with
     s~(e) = (c_+, c_-) e: psi is S_K-linear and commutes with the Frobenius; it carries id (x) tau_K to Theta = 1 (x) tau,
     and the coefficient action of y in W(F_4) to J_y = e_+ y + e_- Frob(y).
  E  2-adic elementary divisors of T on the truncations M = 10 and 12:
     - level 7, letter 5, in the cyclotomic model and in the model O_+ x O_+ (carried by the map of B): equal lists, with
       2 divisors of valuation 1 common to both truncations (O_F/pi^2) and 24 that grow (O_F^12);
     - the group of lifts of the type of level 9 over K with g''_N and g''_P = 1: 2 and 24;
     - the level-7 group carried across Phi (coefficients O_F'): exactly the list of the previous item, doubled,
       hence 4 and 48, the divisors of (O_F^12 + O_F/pi^2) (x) O_F'.

READING, open (may or may not be physics in terms of our current understanding): none is drawn here.
"""
import random
import time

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


# ---------------------------------------------------------------- algebras given by structure constants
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
    """2-adic elementary divisors (valuations) of an integer matrix modulo 2^KB (as in the program of Proposition 9.36)."""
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


def T_for(t, sig, pi, gP, gN, M, D=2):
    pi2 = mul(t, pi, pi)
    two_pi = scal(2, pi)
    mN = matmul(mulmat(t, gN), imgmat(sig))
    return T_big(len(t), mN, mulmat(t, mul(t, pi2, gP)), mulmat(t, mul(t, two_pi, gP)), mulmat(t, gP), D, M)


def divisors_two_truncations(t, sig, pi, gP, gN):
    out = {}
    for M in (10, 12):
        out[M] = sorted(x for x in elem_divs(T_for(t, sig, pi, gP, gN, M)) if x > 0)
    return out


def summary(res):
    s10 = sum(1 for x in res[10] if x == 1)
    s12 = sum(1 for x in res[12] if x == 1)
    g10 = [x for x in res[10] if x > 1]
    g12 = [x for x in res[12] if x > 1]
    return s10, s12, len(g10), len(g12), sum(g10), sum(g12)


random.seed(20261225)
print("Lemma 9.41 and Proposition 9.44: the letter 5 at level seven carried across the Galois-algebra isomorphism")
print()

# ---------------------------------------------------------------- A. the rings and Phi
print("== A. the rings and the isomorphism Phi")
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
x2 = mul(tW3, xg, xg)
F3 = [one3, X, mul(tW3, X, X)]
check(all(v == 0 for v in fX) and all((a - b) % 2 == 0 for a, b in zip(X, x2)) and apply(F3, apply(F3, apply(F3, xg))) == xg,
      "X is a root of x^3 + x + 1 congruent to x^2 modulo 2, and the Frobenius F3: x -> X of W(F_8) has order 3")
Fr2 = [basis(2, 0), [MOD - 1, MOD - 1]]
id2, id3 = ident_imgs(2), ident_imgs(3)

t_Op = tensor_table(tW3, tOF)                       # O_+ : index a*2 + c
phi_p = tensor_imgs(F3, id2)
t_OpR = tensor_table(t_Op, tW2)                     # O_+ (x) W2_R : index (a*2 + c)*2 + d
phi_pR = tensor_imgs(phi_p, id2)
tau_R = tensor_imgs(ident_imgs(6), Fr2)
t_OK = tensor_table(tensor_table(tW3, tW2), tOF)    # O_K : index (a*2 + b)*2 + c
phi_K = tensor_imgs(tensor_imgs(F3, Fr2), id2)
tau_K = tensor_imgs(tensor_imgs(id3, Fr2), id2)
t_OKp = tensor_table(t_OK, tW2)                     # O_K (x) W2_R : index ((a*2 + b)*2 + c)*2 + d
phi_K1 = tensor_imgs(phi_K, id2)
Theta = tensor_imgs(tau_K, Fr2)
one6, one12, one24 = basis(6, 0), basis(12, 0), basis(24, 0)

PhiInv = []
for a in range(3):
    for b in range(2):
        for c in range(2):
            for d in range(2):
                base = kron(basis(3, a), basis(2, c))
                first = kron(base, mul(tW2, basis(2, b), basis(2, d)))
                second = kron(base, mul(tW2, apply(Fr2, basis(2, b)), basis(2, d)))
                PhiInv.append(first + second)
PhiInvMat = imgmat(PhiInv)


def Phi_inv(v):
    return apply(PhiInv, v)


def Phi(w):
    return solve_mod(PhiInvMat, w)


def pmul(p, q):
    return mul(t_OpR, p[:12], q[:12]) + mul(t_OpR, p[12:], q[12:])


def sig_pair(p):
    return apply(phi_pR, p[12:]) + apply(phi_pR, p[:12])


def tau_pair(p):
    return apply(tau_R, p[:12]) + apply(tau_R, p[12:])


ok_mult = ok_phi = ok_tau = True
for _ in range(6):
    x_, y_ = rand_vec(24), rand_vec(24)
    ok_mult &= Phi_inv(mul(t_OKp, x_, y_)) == pmul(Phi_inv(x_), Phi_inv(y_))
    ok_phi &= Phi_inv(apply(phi_K1, x_)) == sig_pair(Phi_inv(x_))
    ok_tau &= Phi_inv(apply(Theta, x_)) == tau_pair(Phi_inv(x_))
check(ok_mult and rank_mod2(PhiInvMat) == 24 and Phi_inv(one24) == basis(12, 0) + basis(12, 0),
      "Phi^-1 = id (x) eps is a ring isomorphism O_K (x) O_F' -> (O_+ (x) W(F_4))^2 (multiplicative on six random pairs; "
      "its matrix has rank 24 modulo 2; it sends 1 to (1, 1))")
check(ok_phi, "Phi^-1 o (phi_K (x) 1) = (s~ (x) 1) o Phi^-1, with s~ (x) 1 = phi on both factors followed by the exchange")
check(ok_tau, "Phi^-1 o (tau_K (x) tau) = (1 (x) tau) o Phi^-1: the coefficient Galois action is tau_K (x) tau after Phi")
print("   time %.1f s" % (time.time() - T0))
print()

# ---------------------------------------------------- B. the cyclotomic ring of Proposition 9.36 and Remark 9.40 (i)
print("== B. the level-7 ring O = Z_2[z]/Phi_28 of the program of Proposition 9.36, its two places, and Remark 9.40 (i)")
Z = sp.symbols('z')
P28 = [int(cf) for cf in reversed(sp.Poly(sp.cyclotomic_poly(28, Z), Z).all_coeffs())]
tO = poly_table(P28[:12])
zp = [basis(12, 0)]
for k in range(1, 28):
    zp.append(mul(tO, zp[-1], basis(12, 1)))


def sig_imgs(e):
    return [zp[(e * j) % 28] for j in range(12)]


S5, S9, S13 = sig_imgs(5), sig_imgs(9), sig_imgs(13)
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
check(mul(tO, e_plus, e_plus) == e_plus and apply(S5, e_plus) == e_minus and apply(S9, e_plus) == e_plus
      and apply(S13, e_plus) == e_minus,
      "the idempotents e_+, e_- of the two places over 2: s_5 and s_13 exchange them, s_9 fixes them")
check((5 * 5 - 9 * 9) % 28 == 0 and (5 * 17) % 28 == 1 and (9 * 25) % 28 == 1 and (5 * 25) % 28 == 13 and (13 * 9) % 28 == 5,
      "in (Z/28)^x: 5^2 = 9^2, 5^-1 = 17, 9^-1 = 25, iota^-1 = s_5 s_9^-1 = s_13, and s_13 s_9 = s_5")
ok_delta = True
for _ in range(4):
    a_, b_ = mul(tO, e_plus, rand_vec(12)), mul(tO, e_plus, rand_vec(12))
    lhs = apply(S5, add(a_, apply(S13, b_)))
    rhs = add(apply(S9, b_), apply(S13, apply(S9, a_)))
    ok_delta &= lhs == rhs
check(ok_delta, "the map (a, b) -> a + s_13(b) from e_+O x e_+O to O carries (s_9 on both factors, then the exchange) to s_5")
r = mul(tO, e_plus, basis(12, 1))
for _ in range(12):
    r2 = mul(tO, r, r)
    f_r = add(add(mul(tO, r2, r), r), e_plus)
    df_r = add(scal(3, r2), e_plus)
    r = sub(r, mul(tO, mul(tO, f_r, inv(tO, add(df_r, e_minus), one12)), e_plus))
r2 = mul(tO, r, r)
f_r = add(add(mul(tO, r2, r), r), e_plus)
Xr = add(add(scal(X[0], e_plus), scal(X[1], r)), scal(X[2], r2))
iz7 = mul(tO, e_plus, basis(12, 7))
rpow = [e_plus, r, r2]
ipow = [e_plus, iz7]
iota_imgs = [mul(tO, rpow[a], ipow[c]) for a in range(3) for c in range(2)]
check(all(v == 0 for v in f_r) and apply(S9, r) == Xr and mul(tO, iz7, iz7) == sub([0] * 12, e_plus)
      and rank_mod2(imgmat(iota_imgs)) == 6 and rank_mod2(mulmat(tO, e_plus)) == 6,
      "r (lifting e_+ z) is a root of x^3 + x + 1 in e_+O with s_9(r) = X(r); x -> r, i -> e_+ z^7 is an isomorphism "
      "W(F_8)[i] -> e_+O carrying F3 (x) 1 to s_9")


def Psi(g):
    """O_+ x O_+ -> O: (a, b) -> iota(a) + s_13(iota(b))."""
    return add(apply(iota_imgs, g[:6]), apply(S13, apply(iota_imgs, g[6:])))


print("   time %.1f s" % (time.time() - T0))
print()

# ---------------------------------------------------------------- C. the walk's norm, Phi, Hilbert 90
print("== C. the walk's norm carried across Phi, and Hilbert's Theorem 90")


def sqrt2(a, nb=KB):
    x = 1
    for k in range(3, nb):
        if (x * x - a) % (1 << (k + 1)):
            x += 1 << (k - 1)
    return x % (1 << nb)


BIG = 1 << (KB + 8)                                 # rho to 2^71, so that k = (-5 + rho)/2^7 is exact modulo 2^64
r0 = sqrt2((-231) % BIG, KB + 8)
rho = [q for q in (r0, (-r0) % BIG) if v2((-5 + q) % MOD) == 7][0]
kk = (((-5 + rho) % BIG) >> 7) % MOD
cN = (-pow(kk * kk, -1, MOD)) % MOD
check(kk % 2 == 1 and v2(cN - 1) == 1,
      "level 7: k = nu/8 is odd and c = -k^-2 has v_2(c - 1) = 1, so v_pi(c - 1) = 2 (Proposition 9.36)")


def cube_root(cc):
    y = cc
    for _ in range(12):
        y = (y - (y * y * y - cc) * pow(3 * y * y, -1, MOD)) % MOD
    return y


ycub = cube_root(cN)
tk = cube_root(pow(kk, -1, MOD))
t_d = prod_table(t_Op, t_Op)
one_d = one6 + one6
sig_d = [[0] * 6 + phi_p[j] for j in range(6)] + [phi_p[j] + [0] * 6 for j in range(6)]
pi_p = add(one6, basis(6, 1))
pi_d = pi_p + pi_p


def rand_unit_d():
    while True:
        g = rand_vec(12)
        if is_unit(t_Op, g[:6]) and is_unit(t_Op, g[6:]):
            return g


h0 = scal(ycub, one6) + one6
bb = rand_unit_d()
h = mul(t_d, mul(t_d, h0, apply(sig_d, bb)), inv(t_d, bb, one_d))
gP = rand_unit_d()
gN = mul(t_d, h, gP)
check(norm6(t_d, sig_d, h, one_d) == scal(cN, one_d) and (ycub ** 3 - cN) % MOD == 0,
      "h = (c^(1/3), 1) s~(b)/b in O_+ x O_+ has norm N(h) = c; g_N = h g_P for a random unit g_P")
e0_2 = basis(2, 0)


def tens1(g):
    return kron(g[:6], e0_2) + kron(g[6:], e0_2)


gPp, gNp = Phi(tens1(gP)), Phi(tens1(gN))
hp = mul(t_OKp, gNp, inv(t_OKp, gPp, one24))
check(norm6(t_OKp, phi_K1, hp, one24) == scal(cN, one24),
      "the norm of h' = Phi(g_N (x) 1)/Phi(g_P (x) 1) over (O_K (x) O_F', phi_K (x) 1) is c (x) 1")
gNpp = scal(tk, basis(12, 1))                       # i k^(-1/3) in O_F inside O_K
check(norm6(t_OK, phi_K, gNpp, one12) == scal(cN, one12),
      "g''_N = i k^(-1/3) in O_F has N_K/F(g''_N) = (g''_N)^6 = c")
gNpp1 = kron(gNpp, e0_2)
a_h90 = mul(t_OKp, hp, inv(t_OKp, gNpp1, one24))
bprime = None
# the sum b' = sum_j a phi(a) ... phi^(j-1)(a) phi^j(t0); a phi(b') = b' - t0 + N(a) phi^6(t0) = b'
for _ in range(50):
    t0 = rand_vec(24)
    acc = [0] * 24
    prefix = one24
    a_pow = a_h90
    tj = t0
    for j in range(6):
        acc = add(acc, mul(t_OKp, prefix, tj))
        prefix = mul(t_OKp, prefix, a_pow)
        a_pow = apply(phi_K1, a_pow)
        tj = apply(phi_K1, tj)
    if is_unit(t_OKp, acc):
        bprime = acc
        break
check(norm6(t_OKp, phi_K1, a_h90, one24) == one24 and bprime is not None
      and mul(t_OKp, a_h90, apply(phi_K1, bprime)) == bprime,
      "Hilbert's Theorem 90: a = h'/(g''_N (x) 1) has norm 1, and b' = sum_j a phi(a)...phi^(j-1)(a) phi^j(t) is a unit "
      "with a phi(b') = b', so h' = (g''_N (x) 1) b'/phi(b')")
pi_Kp = add(one24, basis(24, 2))


def phi_tilde(y, sig):
    out = [[0] * len(y[0]) for _ in y]
    for j, cc in enumerate(y):
        if 2 * j < len(y):
            out[2 * j] = apply(sig, cc)
    return out


def T_apply(t, hh, sig, pi, y):
    pi2 = mul(t, pi, pi)
    two_pi = scal(2, pi)
    A_ = [mul(t, hh, cc) for cc in phi_tilde(y, sig)]
    n = len(y)
    B_ = [[0] * len(y[0]) for _ in range(n)]
    for j, cc in enumerate(y):
        for s, vec in ((0, mul(t, pi2, cc)), (1, scal(-1, mul(t, two_pi, cc))), (2, cc)):
            if j + s < n:
                B_[j + s] = add(B_[j + s], vec)
    return [sub(p_, q_) for p_, q_ in zip(A_, B_)]


ok_conj = True
for _ in range(3):
    y = [[0] * 24] + [rand_vec(24) for _ in range(7)]
    lhs = T_apply(t_OKp, hp, phi_K1, pi_Kp, [mul(t_OKp, bprime, cc) for cc in y])
    rhs = [mul(t_OKp, bprime, cc) for cc in T_apply(t_OKp, gNpp1, phi_K1, pi_Kp, y)]
    ok_conj &= lhs == rhs
check(ok_conj, "T'_h(b' y) = b' (T_K (x) 1)(y) modulo u^8 for random y in u (O_K (x) O_F')[u]: the group of lifts carried "
      "across Phi is G_K(g'') (x) O_F'")
print("   time %.1f s" % (time.time() - T0))
print()

# ---------------------------------------------------------------- D. psi
print("== D. the isomorphism psi and the two structures it carries")
cP = rand_unit_d()
c_plus, c_minus = cP[:6], cP[6:]


def emb_Op_OK(v):
    out = [0] * 12
    for a in range(3):
        for c in range(2):
            out[(a * 2 + 0) * 2 + c] = v[a * 2 + c]
    return out


def emb_W2_OK(y):
    out = [0] * 12
    for b in range(2):
        out[(0 * 2 + b) * 2 + 0] = y[b]
    return out


eps1, eps2 = [], []
for a in range(3):
    for b in range(2):
        for c in range(2):
            base = kron(basis(3, a), basis(2, c))
            eps1.append(kron(base, basis(2, b)))
            eps2.append(kron(base, apply(Fr2, basis(2, b))))


def psi(s):
    return apply(eps1, s[:12]) + apply(eps2, s[12:])


def frob_R(s):
    return (mul(t_OK, apply(phi_K, s[12:]), emb_Op_OK(c_plus))
            + mul(t_OK, apply(phi_K, s[:12]), emb_Op_OK(c_minus)))


def frob_M(n):
    return (mul(t_OpR, apply(phi_pR, n[12:]), kron(c_plus, e0_2))
            + mul(t_OpR, apply(phi_pR, n[:12]), kron(c_minus, e0_2)))


ok1 = ok2 = ok3 = ok4 = True
for _ in range(5):
    s = rand_vec(24)
    rr = rand_vec(12)
    yy = rand_vec(2)
    ok1 &= psi(frob_R(s)) == frob_M(psi(s))
    ok2 &= psi(mul(t_OK, rr, s[:12]) + mul(t_OK, rr, s[12:])) == pmul(Phi_inv(kron(rr, e0_2)), psi(s))
    ok3 &= psi(apply(tau_K, s[:12]) + apply(tau_K, s[12:])) == tau_pair(psi(s))
    yR = kron(one6, yy)
    Jy = mul(t_OK, emb_W2_OK(yy), s[:12]) + mul(t_OK, emb_W2_OK(apply(Fr2, yy)), s[12:])
    ok4 &= psi(Jy) == pmul(yR + yR, psi(s))
check(ok1, "psi commutes with the Frobenius: psi o (phi_R(M) (x) phi_K) = (phi_M (x) 1) o psi")
check(ok2, "psi is S_K-linear, S_K acting on Phi_*(M (x) W(F_4)) through Phi^-1(s (x) 1)")
check(ok3, "psi carries id (x) tau_K to Theta = 1 (x) tau")
check(ok4, "psi carries J_y = e_+ y + e_- Frob(y) to the coefficient action of y in W(F_4)")
print("   time %.1f s" % (time.time() - T0))
print()

# ---------------------------------------------------------------- E. elementary divisors
print("== E. elementary divisors of the group of lifts on the truncations M = 10 and 12")
res_cyc = divisors_two_truncations(tO, S5, add(one12, basis(12, 7)), Psi(gP), Psi(gN))
res_d = divisors_two_truncations(t_d, sig_d, pi_d, gP, gN)
sm = summary(res_d)
check(res_cyc == res_d and sm[0] == sm[1] == 2 and sm[2] == sm[3] == 24 and sm[5] > sm[4],
      "level 7, letter 5: the cyclotomic model and O_+ x O_+ give equal lists; divisors of valuation 1 at M = 10, 12: %d, %d; "
      "growing: %d, %d (sums %d -> %d): O_F^12 + O_F/pi^2" % sm)
print("   time %.1f s" % (time.time() - T0))
res_K = divisors_two_truncations(t_OK, phi_K, add(one12, basis(12, 1)), one12, gNpp)
smK = summary(res_K)
check(smK[0] == smK[1] == 2 and smK[2] == smK[3] == 24 and smK[5] > smK[4],
      "the group of lifts of the type of level 9 over K with g''_N = i k^(-1/3), g''_P = 1: valuation 1 at M = 10, 12: %d, %d; "
      "growing: %d, %d (sums %d -> %d)" % smK)
print("   time %.1f s" % (time.time() - T0))
res_p = divisors_two_truncations(t_OKp, phi_K1, pi_Kp, gPp, gNp)
smp = summary(res_p)
doubled = {M: sorted(res_K[M] * 2) for M in (10, 12)}
doubled7 = {M: sorted(res_d[M] * 2) for M in (10, 12)}
check(res_p == doubled and res_p == doubled7 and smp[0] == smp[1] == 4 and smp[2] == smp[3] == 48,
      "the level-7 group carried across Phi: its lists equal those of G_K(g'') doubled; valuation 1 at M = 10, 12: %d, %d; "
      "growing: %d, %d (sums %d -> %d): (O_F^12 + O_F/pi^2) (x) O_F'" % smp)
print()
print("FAILS %d" % len(FAILS))
for f in FAILS:
    print("  " + f)
print("time %.1f s" % (time.time() - T0))
