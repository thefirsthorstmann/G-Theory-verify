"""28 December 2026. An independent recount of the counts of section_13_1_over_f2_the_pairs_with_legs_not_separated_the_fixed_vectors_of_degree_two_in_a_box.

Method (independent of the code of the first program): polynomials over F2 in s1, s2, s3 are Python integers, the
monomial s1^i s2^j s3^k at bit i + 40 j + 1600 k, multiplied carry-free. The formulas for N*xi_j are
derived here by sympy over Q from w alone (inverse of w2 modulo w1, then the expansion of f1/w1 at
T = infinity) and reduced modulo 2. A rational function A/B of s1, s2 is free of s2 exactly when
A(s1, s2) B(s1, s3) = A(s1, s3) B(s1, s2); that exact test replaces the degree test of the first program.

Counted, for w with coefficients in the box (monomials s1^i s2^j, i <= d1, j <= d2):
  delta = 1: w = (T + eps, mu), xi_1 = 1/mu, xi_2 = eps/mu; both legs satisfy the relations
             (psi+1) xi_1 = a, (psi+1) xi_2 = b with a, b free of the other variable, (a, b) != 0.
  delta = 2: w = (T^2 + p T + q, lam T + mu), N = mu^2 + lam mu p + lam^2 q != 0 (coprime entries);
             first leg: a1 = (psi1+1)xi_1, b1 = (psi1+1)xi_2 free of s2, (psi1+1)xi_3 = s1^2 a1,
             (psi1+1)xi_4 = s1^2 b1, (a1, b1) != 0.
"""
import sys, time
import sympy as sp

SH2, SH3 = 40, 1600

def mul(a, b):
    if bin(a).count("1") > bin(b).count("1"):
        a, b = b, a
    r = 0
    while a:
        low = a & -a
        r ^= b << (low.bit_length() - 1)
        a ^= low
    return r

def mono(i, j, k=0):
    return 1 << (i + SH2 * j + SH3 * k)

def terms(a):
    out = []
    while a:
        low = a & -a
        e = low.bit_length() - 1
        out.append((e % SH2, (e // SH2) % SH2, e // SH3))
        a ^= low
    return out

def psi1(a):  # s1 -> s1^2
    r = 0
    for i, j, k in terms(a):
        r ^= mono(2 * i, j, k)
    return r

def psi2(a):  # s2 -> s2^2
    r = 0
    for i, j, k in terms(a):
        r ^= mono(i, 2 * j, k)
    return r

def to3(a):   # s2 -> s3
    r = 0
    for i, j, k in terms(a):
        assert k == 0
        r ^= mono(i, 0, j)
    return r

def swap12(a):
    r = 0
    for i, j, k in terms(a):
        r ^= mono(j, i, k)
    return r

def free_of_s2(A, B):
    return mul(A, to3(B)) == mul(to3(A), B)

def box(d1, d2):
    mons = [mono(i, j) for i in range(d1 + 1) for j in range(d2 + 1)]
    polys = []
    for c in range(1 << len(mons)):
        p = 0
        for t in range(len(mons)):
            if (c >> t) & 1:
                p ^= mons[t]
        polys.append(p)
    return polys

def derive_formulas():
    """N*xi_j for delta = 2, j = 1..4, as integer polynomials in lam, mu, p, q (derived over Q)."""
    T, lam, mu, p, q, a, b = sp.symbols('T lam mu p q a b')
    w1, w2 = T**2 + p*T + q, lam*T + mu
    # f1 = a T + b with f1 w2 = 1 mod w1, times N
    rem = sp.rem(sp.expand((a*T + b) * w2), w1, T)
    sol = sp.solve([sp.Poly(rem, T).coeff_monomial(T), sp.Poly(rem, T).coeff_monomial(1) - 1], [a, b], dict=True)[0]
    N = sp.resultant(w1, w2, T)
    f1N = sp.expand(sp.simplify((sol[a]*T + sol[b]) * N))
    x = sp.symbols('x')       # x = 1/T
    ser = sp.series((f1N.subs(T, 1/x)) / (w1.subs(T, 1/x)), x, 0, 6).removeO()
    out = [sp.expand(ser.coeff(x, j)) for j in range(1, 5)]
    return sp.expand(N), out, (lam, mu, p, q)

def ev(expr, syms, vals):
    P = sp.Poly(expr, *syms)
    r = 0
    for monom, coeff in P.terms():
        if int(coeff) % 2 == 0:
            continue
        t = mono(0, 0)
        for e, v in zip(monom, vals):
            for _ in range(e):
                t = mul(t, v)
        r ^= t
    return r

def relations_hold(xis_num, N, s1sq, want):
    """xis_num: numerators n_j of xi_j = n_j/N. Returns 2 if the first-leg chain holds with (a,b) != 0."""
    PN = psi1(N)
    den = mul(N, PN)
    c = [mul(psi1(n), N) ^ mul(n, PN) for n in xis_num]
    if not free_of_s2(c[0], den) or not free_of_s2(c[1], den):
        return 0
    if c[0] == 0 and c[1] == 0:
        return 1
    if want == 2:
        return 2
    if c[2] != mul(s1sq, c[0]) or c[3] != mul(s1sq, c[1]):
        return 0
    return 2

if __name__ == "__main__":
    t0 = time.time()
    s1sq = mono(2, 0)
    for d1, d2 in ((1, 1), (2, 1)):
        P = box(d1, d2)
        found = 0
        for eps in P:
            for mu in P[1:]:
                ok = True
                for leg in (0, 1):
                    e, m = (eps, mu) if leg == 0 else (swap12(eps), swap12(mu))
                    if relations_hold([mono(0, 0), e], m, s1sq, 2) != 2:
                        ok = False
                        break
                found += ok
        print("delta=1 box (%d, %d): %d vectors (T + eps, mu) satisfy the relations of both legs, each with (a, b) != 0" % (d1, d2, found))
    N, nx, syms = derive_formulas()
    print("N =", N)
    for j, f in enumerate(nx, 1):
        print("N*xi_%d =" % j, sp.factor(f))
    P = box(1, 1)
    tot = cop = leg1 = 0
    for lam in P:
        for mu in P:
            for p in P:
                for q in P:
                    tot += 1
                    vals = (lam, mu, p, q)
                    Nv = ev(N, syms, vals)
                    if Nv == 0:
                        continue
                    cop += 1
                    nums = [ev(f, syms, vals) for f in nx]
                    if relations_hold(nums, Nv, s1sq, 4) == 2:
                        leg1 += 1
    print("delta=2 box (1, 1): %d candidates, %d with N != 0, %d satisfy the first-leg chain with (a1, b1) != 0" % (tot, cop, leg1))
    print("seconds: %.0f" % (time.time() - t0))
