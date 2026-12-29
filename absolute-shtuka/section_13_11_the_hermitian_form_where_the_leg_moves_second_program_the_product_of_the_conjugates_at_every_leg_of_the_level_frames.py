"""28 December 2026.

Part A. At the frame of the level N (N = 7, 9), for the involution of complex conjugation, the twist with the leg
beta in F_2[zeta_N] keeps a nonzero sesquilinear form on O_N[1/2]^2 exactly when one of the four rank-one equations
of Proposition 13.11.2 has a nonzero solution; by Hilbert's Theorem 90 for the cyclic Galois algebra O_N[1/2]/Q_2(i)
this happens exactly when the product of the six conjugates of its coefficient is 1.  With kappa the product of the
six conjugates of t = 1 - [beta]/pi, the four products are kappa/c(kappa), its conjugate, 64 nu^2 kappa c(kappa) and
its inverse (nu = (t_V + omega_2)/128, t_V = 8 tr V).  The program computes 2^6 kappa = prod (2 - (1 - i)[beta^(2^j)])
in Z/2^K [i][y]/(f), f the Teichmuller lift of a defining polynomial of F_64 or F_8, at every leg, and reports the
2-adic valuations of Im(2^6 kappa) and of (t_V + omega_2)^2 |2^6 kappa|^2 - 2^20.  A valuation below K - 10 certifies
that the product is not 1.  Exact integer arithmetic modulo 2^K throughout.

Part B. Symbolic identities of 13.11.2(iv), 13.11.5(ii), 13.11.10(iv) with sympy.
"""
import sys

K = 160
MOD = 1 << K
FAILS = []


def check(name, ok):
    print(("ok   " if ok else "FAIL ") + name)
    if not ok:
        FAILS.append(name)


def v2(x, cap=K):
    x %= MOD
    if x == 0:
        return cap
    v = 0
    while x % 2 == 0:
        x //= 2
        v += 1
    return v


# ---- polynomials over Z/2^K, lists of coefficients, index = degree -------------------------------------
def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % MOD
    return r


def pmod(a, f):
    """reduce a modulo the monic polynomial f"""
    a = a[:]
    d = len(f) - 1
    for k in range(len(a) - 1, d - 1, -1):
        c = a[k] % MOD
        if c:
            for j in range(d + 1):
                a[k - d + j] = (a[k - d + j] - c * f[j]) % MOD
    a = a[:d] + [0] * max(0, d - len(a))
    return [x % MOD for x in a]


def graeffe(f):
    d = len(f) - 1
    fm = [(-c if k % 2 else c) % MOD for k, c in enumerate(f)]
    pr = pmul(f, fm)
    sgn = -1 if d % 2 else 1
    return [(sgn * pr[2 * k]) % MOD for k in range(d + 1)]


def teichmuller_poly(g):
    f = [c % MOD for c in g]
    for _ in range(K + 8):
        f = graeffe(f)
    return f


# ---- the ring Z/2^K [i][y]/(f): elements are pairs (re, im) of reduced polynomials ----------------------
def rmul(x, y, f):
    a, b = x
    c, d = y
    ac, bd, ad, bc = pmul(a, c), pmul(b, d), pmul(a, d), pmul(b, c)
    n = max(len(ac), len(bd))
    re = [((ac[k] if k < len(ac) else 0) - (bd[k] if k < len(bd) else 0)) % MOD for k in range(n)]
    n = max(len(ad), len(bc))
    im = [((ad[k] if k < len(ad) else 0) + (bc[k] if k < len(bc) else 0)) % MOD for k in range(n)]
    return (pmod(re, f), pmod(im, f))


def ypow(e, f):
    d = len(f) - 1
    r = [1] + [0] * (d - 1)
    base = [0, 1] + [0] * (d - 2) if d > 1 else [0]
    while e:
        if e & 1:
            r = pmod(pmul(r, base), f)
        base = pmod(pmul(base, base), f)
        e >>= 1
    return r


def scaled_kappa(m, f, d):
    """2^d * prod_{j<d} (1 - theta^(2^j) x), x = (1 - i)/2, theta = y^m (m = None: theta = 0).
    Returns (A, B, constant_ok)."""
    one = ([1] + [0] * (d - 1), [0] * d)
    if m is None:
        return (2 ** d, 0, True)
    prod = one
    for j in range(d):
        th = ypow(m * (1 << j), f)
        # factor = 2 - (1 - i) th = (2 - th) + i th
        re = [(-c) % MOD for c in th]
        re[0] = (re[0] + 2) % MOD
        prod = rmul(prod, (re, th[:]), f)
    re, im = prod
    const = all(c == 0 for c in re[1:]) and all(c == 0 for c in im[1:])
    return (re[0], im[0], const)


def cmul(x, y):
    return ((x[0] * y[0] - x[1] * y[1]) % MOD, (x[0] * y[1] + x[1] * y[0]) % MOD)


def sqrt2adic(D, t):
    w = 1
    for k in range(3, K + 3):
        if (w * w - D) % (1 << (k + 1)):
            w += 1 << (k - 1)
    w %= MOD
    if (w + t) % 128:
        w = (-w) % MOD
    return w


def signed(x):
    x %= MOD
    return x - MOD if x > MOD // 2 else x


def part_a():
    print("Part A: kappa at every leg of the frames of the levels 7 and 9, modulo 2^%d" % K)
    g9 = [1, 1, 0, 0, 0, 0, 1]          # y^6 + y + 1
    g7 = [1, 1, 0, 1]                   # y^3 + y + 1
    # A1: primitivity of y^6 + y + 1 over F_2 (order of y is 63) and Teichmuller lifts
    def order_mod2(g, n):
        global MOD
        saved = MOD
        MOD = 2
        divs = [e for e in range(1, n + 1) if n % e == 0]
        orders = [e for e in divs if ypow(e, g) == [1] + [0] * (len(g) - 2)]
        MOD = saved
        return min(orders)
    check("A1 y^6+y+1 has order 63 over F_2", order_mod2(g9, 63) == 63)
    check("A1 y^3+y+1 has order 7 over F_2", order_mod2(g7, 7) == 7)
    f9, f7 = teichmuller_poly(g9), teichmuller_poly(g7)
    check("A1 y^63 = 1 modulo (f9, 2^K)", ypow(63, f9) == [1, 0, 0, 0, 0, 0])
    check("A1 y^7 = 1 modulo (f7, 2^K)", ypow(7, f7) == [1, 0, 0])
    print("     f7 =", [signed(c) % 2 ** 20 for c in f7], "(coefficients modulo 2^20)")
    results = {}
    for (N, tV, D) in ((7, -5, -231), (9, 1, -255)):
        w2 = sqrt2adic(D, tV)
        check("A6 level %d: omega_2^2 = D, omega_2 = -t modulo 128" % N, (w2 * w2 - D) % (MOD >> 1) == 0 and (w2 + tV) % 128 == 0)
        s = (tV + w2) % MOD
        check("A6 level %d: nu = (t + omega_2)/128 is a unit (v2(t + omega_2) = 7)" % N, v2(s) == 7)
        nu = s >> 7
        check("A6 level %d: nu^2 != 1" % N, v2(nu * nu - 1) < K - 20)
        print("     level %d: v2(nu^2 - 1) = %d" % (N, v2(nu * nu - 1)))
        s2 = (s * s) % MOD
        legs = []
        if N == 9:
            for m in [None] + list(range(63)):
                A, B, const = scaled_kappa(m, f9, 6)
                legs.append(("0" if m is None else "y^%d" % m, m, A, B, const))
        else:
            parts = {}
            for m in [None] + list(range(7)):
                A, B, const = scaled_kappa(m, f7, 3)
                parts[m] = (A, B, const)
            for m1 in [None] + list(range(7)):
                for m2 in [None] + list(range(7)):
                    a1, a2 = parts[m1], parts[m2]
                    A, B = cmul(a1[:2], a2[:2])
                    nm = "(%s, %s)" % ("0" if m1 is None else "y^%d" % m1, "0" if m2 is None else "y^%d" % m2)
                    legs.append((nm, (m1, m2), A, B, a1[2] and a2[2]))
        check("A2 level %d: every product is constant in y (%d legs)" % (N, len(legs)), all(l[4] for l in legs))
        undecided = []
        kept = []
        for (nm, m, A, B, const) in legs:
            vb = v2(B)
            delta = (s2 * ((A * A + B * B) % MOD) - (1 << 20)) % MOD
            vd = v2(delta)
            anti = vb >= K - 10
            diag = vd >= K - 30
            if anti or diag:
                kept.append((nm, anti, diag))
            results[(N, nm)] = (signed(A), signed(B), vb, vd)
        print("     level %d: legs at which a test passes to precision: %s" % (N, kept))
        zero_name = "0" if N == 9 else "(0, 0)"
        check("A5 level %d: at leg 0 the anti-diagonal test passes and the diagonal fails" % N,
              results[(N, zero_name)][2] >= K - 10 and results[(N, zero_name)][3] < K - 30)
        check("A4 level %d: at each of the 63 nonzero legs both tests fail" % N, [k[0] for k in kept] == [zero_name])
        vbs = sorted(set(results[(N, l[0])][2] for l in legs if l[0] != zero_name))
        vds = sorted(set(results[(N, l[0])][3] for l in legs if l[0] != zero_name))
        print("     level %d: valuations of Im(2^6 kappa) at nonzero legs: %s; of the diagonal test: %s" % (N, vbs, vds))
    # A3: the exact values of the first program
    check("A3 leg 0 at level 9: 2^6 kappa = 64", results[(9, "0")][:2] == (64, 0))
    check("A3 leg 1 = y^0 at level 9: 2^6 kappa = -8i", results[(9, "y^0")][:2] == (0, -8))
    check("A3 leg (1, 1) at level 7: 2^6 kappa = -8i", results[(7, "(y^0, y^0)")][:2] == (0, -8))
    o9 = [m for m in range(63) if m % 7 == 0 and m % 21 != 0]
    o3 = [21, 42]
    check("A3 level 9, the six elements of order 9: 48 - 8i", all(results[(9, "y^%d" % m)][:2] == (48, -8) for m in o9) and len(o9) == 6)
    check("A3 level 9, the two elements of order 3: -72 - 368i", all(results[(9, "y^%d" % m)][:2] == (-72, -368) for m in o3))
    # level 7: reduction of zeta_7^j has components in the two Frobenius orbits {y, y^2, y^4} and {y^3, y^5, y^6}
    pairs = [(a, b) for a in (1, 2, 4) for b in (3, 5, 6)] + [(b, a) for a in (1, 2, 4) for b in (3, 5, 6)]
    check("A3 level 7, legs with one component in each nontrivial orbit: 56 - 64i",
          all(results[(7, "(y^%d, y^%d)" % p)][:2] == (56, -64) for p in pairs))
    print("     sample values 2^6 kappa (signed, exact when small):")
    for key in [(9, "y^1"), (9, "y^9"), (7, "(y^1, 0)"), (7, "(y^1, y^1)"), (7, "(y^0, 0)")]:
        A, B, vb, vd = results[key]
        print("       level %d leg %s: v2(Im) = %d, v2(diagonal test) = %d" % (key[0], key[1], vb, vd))


def part_b():
    print("Part B: symbolic identities")
    import sympy as sp
    A, I = sp.symbols("A"), sp.I
    pi = 1 + I
    cpi = sp.conjugate(pi)
    xi = pi - A
    cxi = cpi - A                      # c fixes A = [a]
    t, ct = xi / pi, cxi / cpi
    check("B1 c(pi) = -i pi", sp.simplify(cpi + I * pi) == 0)
    check("B1 c(xi) = xi - 2i", sp.simplify(cxi - (xi - 2 * I)) == 0)
    check("B1 xi^2 + c(xi)^2 = 2A(A - 2)", sp.expand(xi ** 2 + cxi ** 2 - 2 * A * (A - 2)) == 0)
    check("B1 t/c(t) = -i xi/c(xi)", sp.simplify(t / ct + I * xi / cxi) == 0)
    check("B1 c(t) = i (t - pi)", sp.simplify(ct - I * (t - pi)) == 0)
    check("B1 2/pi = -i pi", sp.simplify(2 / pi + I * pi) == 0)
    # 13.11.15(v) exact values, recomputed with sympy from the definitions
    x = (1 - I) / 2
    z7 = sp.exp(2 * sp.pi * I / 7)
    k7 = sp.expand(sum(x ** j for j in range(7)))
    check("B1 level 7: 1 + x + ... + x^6 = 7/8 - i", sp.simplify(k7 - (sp.Rational(7, 8) - I)) == 0)
    check("B1 level 9: 1 + x^3 + x^6 = 3/4 - i/8", sp.simplify(sp.expand(1 + x ** 3 + x ** 6) - (sp.Rational(3, 4) - I / 8)) == 0)
    check("B1 level 9: (1 + x + x^2)^3 = -9/8 - 23i/4", sp.simplify(sp.expand((1 + x + x ** 2) ** 3) - (-sp.Rational(9, 8) - sp.Rational(23, 4) * I)) == 0)
    check("B1 leg 1: t^6 = -i/8", sp.simplify(sp.expand((1 - x) ** 6) + I / 8) == 0)


if __name__ == "__main__":
    part_a()
    part_b()
    print("FAILS in all: %d" % len(FAILS))
    for f in FAILS:
        print("  " + f)
    sys.exit(1 if FAILS else 0)
