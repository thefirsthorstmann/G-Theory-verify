"""Checks Remark 10.7 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

A second program for the moves of the lattices: it evaluates products of letters at a place over 2, where
section_10_the_octahedral_lattice_realizes_the_least_displacement_at_2.py reduces modulo pi; the two share only the
arithmetic of Gaussian rationals and the matrices of the frames. It checks the unit below the diagonal in Lambda, the
odd norms of 1 + zeta_N^m, and explicit products of letters at (7, 3), (9, 2) and (14, 5).

The statement. As in section_10_the_octahedral_lattice_realizes_the_least_displacement_at_2.py: in Lambda = O e1 + O (1,
1)/(1 + i) the third turn has a unit at 2 below the diagonal, and in O^2 the coroots of successive letters add because 1
+ zeta_N^m has odd norm for every unit momentum m. So d letters move each lattice by exactly d coroots, that is by 2d in
units of pi = 1 + i.

The method. Check 5: for each of the 8 third turns F, the entry (A^-1 F A)_21, with A the matrix of the basis e1, (1,
1)/(1 + i) of Lambda, is a Gaussian integer of odd norm. Check 6: zeta^-a + zeta^a, zeta = zeta_2N, has odd norm for
every unit a modulo 2N at N = 7, 9, 14 and 18 (resultants with the cyclotomic polynomial, sympy). Check 7: an explicit
product of d letters is evaluated at one place over 2. The completion of Q(zeta_K), K = lcm(2N, 4), is Q_2(i)[y]/(G(y)),
with G a 2-adic factor of the cyclotomic polynomial of order K/4, lifted by Hensel's lemma from a factor modulo 2 to
precision 2^80. The least valuation at pi of the entries of the product is computed for Lambda and for O^2, at (N, b, d)
= (7, 3, 2), (9, 2, 1) and (14, 5, 4), for three third turns and the units 1 and 3, 15 cases (3 is not a unit modulo
18); it is exactly -d in both lattices. Exact rational arithmetic. The checks are numbered 5 to 7, after the four of the
first program. The program prints OK or FAIL with a detail for each check, then the 15 products of check 7, one per
line, with the pair, the third turn as a quaternion (a, b, c, d) = a + b i + c j + d k, the unit and the two least
valuations, and a last line ALL True 3 of 3 when all hold; it exits with status 0 in every case. The 15 lines are
printed by a block added for version 7, between the lines # Addition for version 7 and # End of the addition, which
computes nothing.

Command line: python3 section_10_second_program_the_move_of_each_lattice_computed_directly_modulo_pi.py. Runtime under
two seconds. A deprecation warning from sympy 1.13 or later may be printed on standard error; it does not affect the
result.
"""
from fractions import Fraction as Fr
import itertools, sympy as sp
def gmul(x, y): return (x[0]*y[0] - x[1]*y[1], x[0]*y[1] + x[1]*y[0])
def gadd(x, y): return (x[0] + y[0], x[1] + y[1])
def mmul(A, B): return [[gadd(gmul(A[r][0], B[0][c]), gmul(A[r][1], B[1][c])) for c in range(2)] for r in range(2)]
h = Fr(1, 2); A = [[(Fr(1), Fr(0)), (h, -h)], [(Fr(0), Fr(0)), (h, -h)]]; Ai = [[(Fr(1), Fr(0)), (Fr(-1), Fr(0))], [(Fr(0), Fr(0)), (Fr(1), Fr(1))]]
def su2(a, b, c, d): return [[(a, b), (c, d)], [(-c, d), (a, -b)]]
third = [tuple(Fr(s, 2) for s in (1,) + sg) for sg in itertools.product((1, -1), repeat=3)]
res = []
def check(name, ok, detail=""):
    res.append(bool(ok)); print(("OK  " if ok else "FAIL"), name, ("| " + detail) if detail else "")
g21 = [mmul(mmul(Ai, su2(*q)), A)[1][0] for q in third]
odd = [((x[0]*x[0] + x[1]*x[1]).numerator % 2 == 1 and (x[0]*x[0] + x[1]*x[1]).denominator == 1) for x in g21]
check("5: for each of the 8 third turns, (A^-1 F A)_21 is a Gaussian integer of odd norm (a unit modulo pi)", all(odd), str([f"{x[0]}+{x[1]}i" for x in g21]))
z = sp.symbols("z"); ok = True; det_ = []
for N in (7, 9, 14, 18):
    M = 2 * N; Phi = sp.cyclotomic_poly(M, z); us = [a for a in range(1, M) if sp.gcd(a, M) == 1]
    nm = [int(sp.resultant(Phi, z**(M - a) + z**a, z)) for a in us]; ok = ok and all(n % 2 for n in nm); det_.append(f"N={N}: {sorted(set(abs(n) for n in nm))}")
check("6: every zeta^-a + zeta^a has odd norm at N = 7, 9, 14, 18, so the frames' moves of O^2 do not cancel modulo pi", ok, "; ".join(det_))
# 7: explicit 2-adic evaluation. The completion at a place over 2 of Q(zeta_K), K = lcm(2N, 4) = 4K', is Q_2(i)[y]/(G(y)), G a
# 2-adic factor of Phi_K'(y) lifted from a factor modulo 2; v_pi of sum_k c_k y^k (c_k in Q_2(i)) is min_k v_pi(c_k).
PREC = 2**80
def hensel_factor(K1):
    y = sp.symbols("y"); P = sp.Poly(sp.cyclotomic_poly(K1, y), y)
    g0 = sp.Poly(sp.factor_list(P.as_expr(), modulus=2)[1][0][0], y)
    g0 = sp.Poly([int(c) % 2 for c in g0.all_coeffs()], y)
    h0 = sp.Poly(sp.div(P, g0, modulus=2)[0].as_expr(), y); h0 = sp.Poly([int(c) % 2 for c in h0.all_coeffs()], y)
    s, t, one = sp.gcdex(g0, h0, modulus=2) if False else (None, None, None)
    s, t = sp.invert(g0, h0, modulus=2), sp.invert(h0, g0, modulus=2)   # s g0 = 1 mod h0, t h0 = 1 mod g0
    g, hh = g0, h0; mod = 2
    while mod < PREC:
        mod2 = mod * mod; e = sp.Poly(((P - g * hh).as_expr()), y)
        dg = sp.rem(sp.Poly(t.as_expr(), y) * e, g, domain="ZZ"); dh = sp.rem(sp.Poly(s.as_expr(), y) * e, hh, domain="ZZ")
        g = sp.Poly([int(c) % mod2 for c in (g + dg).all_coeffs()], y); hh = sp.Poly([int(c) % mod2 for c in (hh + dh).all_coeffs()], y)
        # refresh the Bezout pair modulo mod2 by one Newton step
        u_ = sp.rem(sp.Poly(s.as_expr(), y) * g + sp.Poly(t.as_expr(), y) * hh - 1, g * hh, domain="ZZ")
        s = sp.Poly([int(c) % mod2 for c in sp.rem(sp.Poly(s.as_expr(), y) * (1 - u_), hh, domain="ZZ").all_coeffs()], y)
        t = sp.Poly([int(c) % mod2 for c in sp.rem(sp.Poly(t.as_expr(), y) * (1 - u_), g, domain="ZZ").all_coeffs()], y)
        mod = mod2
    assert all(int(c) % PREC == 0 for c in (P - g * hh).all_coeffs()), "hensel"
    return g, y
def vpi_gauss(a, b):     # a + b i with a, b rationals known modulo PREC-ish; v_pi = v_2(a^2 + b^2)
    n = a * a + b * b
    if n == 0: return 10**6
    n = Fr(n); v = 0; num, den = n.numerator, n.denominator
    while num % 2 == 0: num //= 2; v += 1
    while den % 2 == 0: den //= 2; v -= 1
    return v
def letters_valuation(N, b, d, q, a0, lattice):
    K = 4 * N // sp.gcd(N, 2) if N % 2 else 2 * N if (2 * N) % 4 == 0 else 4 * N
    K = sp.ilcm(2 * N, 4); K1 = K // 4
    G, y = hensel_factor(K1)
    # w = zeta_K = i^alpha * zeta_K1^beta with alpha K1 + 4 beta = 1 mod K: zeta_K = exp(2 pi i/K)
    alpha = next(al for al in range(4) if (al * K1 - 1) % 4 == 0); beta = ((1 - alpha * K1) // 4) % K1
    assert (alpha * K1 + 4 * beta - 1) % K == 0
    # elements: dict (e, k) -> Fraction for i^e y^k, reduced mod i^2+1 and mod G (monic, 2-adic integer coefficients)
    Gc = [int(c) for c in G.all_coeffs()]; f = len(Gc) - 1
    def red(poly):   # poly: dict (e, k) -> Fr, any k
        out = {}
        for (e, k), c in poly.items():
            e2 = e % 4; sgn = 1 if e2 < 2 else -1; e2 %= 2
            out[(e2, k)] = out.get((e2, k), 0) + sgn * c
        # reduce y-degree modulo G
        for e in (0, 1):
            ks = sorted([k for (ee, k) in out if ee == e], reverse=True)
            maxk = max(ks) if ks else -1
            for k in range(maxk, f - 1, -1):
                c = out.get((e, k), 0)
                if c:
                    out[(e, k)] = 0
                    for j in range(1, f + 1):
                        out[(e, k - j)] = out.get((e, k - j), 0) - c * Gc[j]
        return {key: (Fr(c.numerator % (PREC * c.denominator), c.denominator) if False else c) for key, c in out.items() if c}
    def zeta2N(m):   # zeta_2N^m = zeta_K^(m K/2N) = i^(alpha s) y^(beta s), s = m K/(2N)
        s = (m * K // (2 * N)) % K
        return {((alpha * s) % 4, (beta * s) % K1): Fr(1)}
    def pmul(x, y_):
        out = {}
        for (e1, k1), c1 in x.items():
            for (e2, k2), c2 in y_.items():
                out[(e1 + e2, k1 + k2)] = out.get((e1 + e2, k1 + k2), 0) + c1 * c2
        return red(out)
    def padd(x, y_):
        out = dict(x)
        for kk, c in y_.items(): out[kk] = out.get(kk, 0) + c
        return {kk: c for kk, c in out.items() if c}
    def gauss(z_):   # Gaussian rational as element
        return red({(0, 0): z_[0], (1, 0): z_[1]})
    def matmul(X, Y): return [[padd(pmul(X[r][0], Y[0][c]), pmul(X[r][1], Y[1][c])) for c in range(2)] for r in range(2)]
    Fm = [[gauss(e) for e in row] for row in su2(*q)]
    Am = [[gauss(e) for e in row] for row in A]; Aim = [[gauss(e) for e in row] for row in Ai]
    # sigma_b acts on zeta_2N by zeta_2N -> zeta_2N^(b') with b' odd, b' = b mod N (Proposition 9.4's letters)
    bp = min(t for t in range(1, 2 * N) if t % N == b % N and t % 2 == 1 and (N % 2 == 1 or t % 4 == 1))   # the exponent of the twist: r odd, r = b mod N, r = 1 mod 4 at even N
    Y = [[{(0, 0): Fr(1)}, {}], [{}, {(0, 0): Fr(1)}]]; a = a0
    for j in range(d):
        E = [[zeta2N(-a % (2 * N)), {}], [{}, zeta2N(a % (2 * N))]]
        Y = matmul(Y, matmul(Fm, E)); a = (a * bp) % (2 * N)
    X = matmul(matmul(Aim, Y), Am) if lattice == "Lambda" else Y
    def vpi(el):
        return min((vpi_gauss(el.get((0, k), 0), el.get((1, k), 0)) for k in range(f)), default=10**6)
    return min(vpi(X[r][c]) for r in range(2) for c in range(2))
ok7 = True; out7 = []
for (N, b, d) in ((7, 3, 2), (9, 2, 1), (14, 5, 4)):
    for q in third[:3]:
        for a0 in (1, 3):
            if sp.gcd(a0, 2 * N) != 1: continue
            vL = letters_valuation(N, b, d, q, a0, "Lambda"); vO = letters_valuation(N, b, d, q, a0, "O2")
            ok7 = ok7 and vL == -d and vO == -d; out7.append(f"({N},{b}) a={a0}: {vL},{vO}")
check("7: explicit products at one place over 2: least valuation exactly -d for Lambda and O^2 (move exactly 2d)", ok7, "; ".join(out7[:6]) + f" ... {len(out7)} cases")
# Addition for version 7: each explicit product of check 7 on its own line (this block only prints).
k_ = 0
for (N_, b_, d_) in ((7, 3, 2), (9, 2, 1), (14, 5, 4)):
    for q_ in third[:3]:
        for a_ in (1, 3):
            if sp.gcd(a_, 2 * N_) != 1: continue
            qs_ = ", ".join(str(c_) for c_ in q_)
            print(f"     7: (N, b, d) = ({N_}, {b_}, {d_}), third turn ({qs_}), a = {a_}: least valuations at pi in "
                  f"Lambda and in O^2: {out7[k_].split(': ')[1]}")
            k_ += 1
# End of the addition
print("ALL", all(res), sum(res), "of", len(res))
