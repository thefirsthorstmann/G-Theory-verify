#!/usr/bin/env python3
"""The Serre-Tate iteration at a moving leg, in the equal-characteristic analogue at every finite order
(24 December 2026).

The program treats the characteristic-zero legs of Proposition 13.2.12, the congruence at sigma(xi)^4, in the
equal-characteristic analogue with a moving leg.

Builds on section_13_2_proposition_13_2_9_the_serre_tate_normal_form_at_t_mu_at_every_finite_order.py (Proposition 13.2.9: the Serre-Tate normal form at t^mu, the leg fixed at t = 0, over F_2[eps]/(eps^n)) and on
Proposition 13.2.12. Here A = F_2[eps]/(eps^n), the leg is xi = t - zeta with zeta in the maximal ideal of A
(zeta = eps unless stated), sigma is the Frobenius of A extended to A[[t]] with sigma(t) = t, so sigma(xi) = t - zeta^2,
and in characteristic 2, xi^4 = t^4 + zeta^4 and sigma(xi)^4 = t^4 + zeta^8. b0 = xi^mu, mu = (2, -2);
H0^xi = {h12 in xi^4 A[[t]]} is the stabilizer of y_xi = b0 Lambda_0; H1^xi = b0^-1 H0^xi b0 = {g21 in xi^4 A[[t]]};
phi_xi(g) = sigma(b0) sigma(g) sigma(b0)^-1, which for g = [[a, b], [xi^4 w, d]] is [[sa, sigma(xi)^4 sb], [sw, sd]].
The iteration: write k = g n-(z) with g in H1^xi and z the Weierstrass remainder of k21/k22 modulo xi^4 (a polynomial
in t of degree below 4), and replace k by n-(z) phi_xi(g).

Pinned, all exact (power series in t truncated at a degree D chosen so that every remainder is exact; each run is
repeated at D + 32 and agrees):
- L1. The congruence at sigma(xi)^4: for h in H0^xi, sigma(h) lies in H0^sigma(xi); for n >= 5 it need not lie in
  H0^xi (h12 = xi^4 gives sigma(h)12 = t^4 + zeta^8, whose remainder modulo xi^4 is zeta^4 + zeta^8, non-zero for
  zeta = eps); for n <= 4, xi^4 = t^4 and the moving leg is invisible in the congruence.
- L2. For n = 2..12 and 25 random k = 1 modulo eps for each n (and random zeta for n = 6, 9, 12), the iteration stops:
  g_i = 1 after at most ceil(log2 n) steps (attained for every n), the factor g_i being 1 modulo eps^(2^i); the
  conjugating element
  Gamma = g_0 g_1 ... lies in H1^xi and k phi_xi(Gamma) = Gamma n-(Z) holds exactly (compared below the truncation,
  which the Weierstrass divisions lower by at most 2n + 8 coefficients here).
- L3. The normal form is invariant: for random gamma in H1^xi with gamma = 1 modulo eps, the iteration applied to
  gamma^-1 n-(Z) phi_xi(gamma) returns Z.
- L4. The normal form is functorial in A: the normal form of k modulo eps^m is Z modulo eps^m, for every m < n.
- L5. On this non-perfect base the coordinates survive: the normal form of n-(eps) is eps, not 0 (sigma(w) = eps has no
  solution in A); compare section_13_2_propositions_13_2_11_and_13_2_12_the_two_contractions_over_a_perfect_ring_and_the_legs_of_characteristic_zero.py, where over a perfect ring the same coordinates are removed.

READING, open (may or may not be physics in terms of our current understanding): none in this program.
"""
import math
import random
import time

T_START = time.time()
random.seed(20261224)
FAILS = []
NCHECK = [0]


def claim(tag, ok, detail=""):
    NCHECK[0] += 1
    print(("HOLD  " if ok else "FAIL  ") + tag + (("  [" + detail + "]") if detail else ""))
    if not ok:
        FAILS.append(tag)


class Ring:
    """F_2[eps, t]/(eps^n, t^D), packed into one integer: the coefficient of t^j (an n-bit mask in eps) sits at bits
    j*SW .. j*SW + n - 1 with slot width SW = 2n, so that products of two slots do not spill."""

    def __init__(self, n, D):
        self.n, self.D, self.SW = n, D, 2 * n
        self.CM = (1 << n) - 1
        self.MASK = 0
        for j in range(D):
            self.MASK |= self.CM << (j * self.SW)
        self.SPREAD = []
        for m in range(1 << min(n, 16)):
            out = 0
            for e in range(n):
                if (m >> e) & 1 and 2 * e < n:
                    out |= 1 << (2 * e)
            self.SPREAD.append(out)

    def mul(self, f, g):
        if f == 0 or g == 0:
            return 0
        if bin(f).count("1") > bin(g).count("1"):
            f, g = g, f
        r = 0
        while f:
            low = f & -f
            r ^= g << (low.bit_length() - 1)
            f ^= low
        return r & self.MASK

    def coeff(self, f, j):
        return (f >> (j * self.SW)) & self.CM

    def from_coeffs(self, cs):
        f = 0
        for j, c in enumerate(cs[:self.D]):
            f |= (c & self.CM) << (j * self.SW)
        return f

    def sigma(self, f):
        out = 0
        j = 0
        while f:
            c = f & self.CM
            if c:
                out |= self.SPREAD[c] << (j * self.SW)
            f >>= self.SW
            j += 1
        return out

    def inv_unit(self, f):
        """inverse of a unit u = 1 + e with e divisible by eps: u^-1 = 1 + e + e^2 + ... (finite)."""
        assert self.coeff(f, 0) & 1 == 1
        e = f ^ 1                                     # here e is divisible by eps, so e^n = 0 and the sum is finite
        inv = 1
        term = 1
        for _ in range(self.D * self.n + 1):
            term = self.mul(term, e)
            if term == 0:
                break
            inv ^= term
        assert self.mul(inv, f) == 1
        return inv

    def wdiv(self, f, zeta4):
        """Weierstrass division by xi^4 = t^4 + zeta^4 (characteristic 2): f = q xi^4 + rem, deg rem < 4."""
        cs = [self.coeff(f, j) for j in range(self.D)]
        q = [0] * self.D
        z4 = zeta4
        for j in range(self.D - 1, 3, -1):
            c = cs[j]
            if c:
                q[j - 4] ^= c
                cs[j - 4] ^= amul(c, z4, self.n)
                cs[j] = 0
        return self.from_coeffs(q), self.from_coeffs(cs[:4])


def amul(a, b, n):
    r = 0
    while a:
        low = a & -a
        r ^= b << (low.bit_length() - 1)
        a ^= low
    return r & ((1 << n) - 1)


def apow(a, e, n):
    r = 1
    for _ in range(e):
        r = amul(r, a, n)
    return r


def mmul(R, A_, B_):
    return [[R.mul(A_[i][0], B_[0][j]) ^ R.mul(A_[i][1], B_[1][j]) for j in range(2)] for i in range(2)]


def nminus(z):
    return [[1, 0], [z, 1]]


def phi_xi(R, g, zeta):
    """g in H1^xi: g21 = xi^4 w; returns [[sa, sigma(xi)^4 sb], [sw, sd]]."""
    z4 = apow(zeta, 4, R.n)
    w, rem = R.wdiv(g[1][0], z4)
    assert rem == 0
    sz8 = apow(zeta, 8, R.n)
    sxi4 = R.from_coeffs([sz8, 0, 0, 0, 1])          # t^4 + zeta^8
    return [[R.sigma(g[0][0]), R.mul(sxi4, R.sigma(g[0][1]))], [R.sigma(w), R.sigma(g[1][1])]]


def minv(R, g):
    det = R.mul(g[0][0], g[1][1]) ^ R.mul(g[0][1], g[1][0])
    di = R.inv_unit(det)
    return [[R.mul(di, g[1][1]), R.mul(di, g[0][1])], [R.mul(di, g[1][0]), R.mul(di, g[0][0])]]


def normal_form(R, k, zeta):
    """the iteration; returns (Z, Gamma, steps, factors' eps-orders)."""
    z4 = apow(zeta, 4, R.n)
    Gamma = [[1, 0], [0, 1]]
    steps = 0
    orders = []
    for it in range(64):
        k22i = R.inv_unit(k[1][1])
        ratio = R.mul(k[1][0], k22i)
        _, z = R.wdiv(ratio, z4)
        g = mmul(R, k, nminus(z))                     # n-(z)^-1 = n-(z) in characteristic 2
        if g == [[1, 0], [0, 1]]:
            return z, Gamma, steps, orders
        # eps-order of g - 1
        e = g[0][0] ^ 1 | g[0][1] | g[1][0] | g[1][1] ^ 1
        o = R.n
        for j in range(R.D):
            c = R.coeff(e, j)
            if c:
                o = min(o, (c & -c).bit_length() - 1)
        orders.append(o)
        Gamma = mmul(R, Gamma, g)
        k = mmul(R, nminus(z), phi_xi(R, g, zeta))
        steps += 1
    raise RuntimeError("no termination")


def rand_A(n, eps_div=True):
    a = random.getrandbits(n)
    return (a & ~1) if eps_div else a


def rand_series(R, deg, eps_div=True):
    return R.from_coeffs([rand_A(R.n, eps_div) for _ in range(deg)])


def rand_k(R, deg=10):
    """k = 1 modulo eps, generic."""
    return [[1 ^ rand_series(R, deg), rand_series(R, deg)], [rand_series(R, deg), 1 ^ rand_series(R, deg)]]


def rand_H1(R, zeta, deg=8):
    """gamma in H1^xi, gamma = 1 modulo eps: gamma21 = xi^4 w."""
    xi4 = R.from_coeffs([apow(zeta, 4, R.n), 0, 0, 0, 1])
    return [[1 ^ rand_series(R, deg), rand_series(R, deg)], [R.mul(xi4, rand_series(R, deg)), 1 ^ rand_series(R, deg)]]


# L1 -------------------------------------------------------------------------------------------------
ok_in, ok_out, ok_small = True, True, True
for n in range(2, 13):
    R = Ring(n, 40)
    zeta = 2                                          # eps
    xi4 = R.from_coeffs([apow(zeta, 4, n), 0, 0, 0, 1])
    sxi4 = R.from_coeffs([apow(zeta, 8, n), 0, 0, 0, 1])
    for _ in range(10):
        h12 = R.mul(xi4, rand_series(R, 8, eps_div=False))
        s12 = R.sigma(h12)
        _, rem_s = R.wdiv(s12, apow(zeta, 8, n))
        ok_in &= rem_s == 0
    _, rem = R.wdiv(R.sigma(xi4), apow(zeta, 4, n))
    expect = R.from_coeffs([apow(zeta, 4, n) ^ apow(zeta, 8, n)])
    ok_out &= (rem == expect)
    if n >= 5:
        ok_out &= rem != 0
    else:
        ok_small &= (xi4 == R.from_coeffs([0, 0, 0, 0, 1]) and rem == 0)
claim("L1 sigma(H0^xi) lies in H0^sigma(xi) (the (1,2) entry divisible by t^4 + zeta^8), n = 2..12", ok_in)
claim("L1 sigma(xi^4) has remainder zeta^4 + zeta^8 modulo xi^4, non-zero for n >= 5: H0^sigma(xi) differs from H0^xi",
      ok_out)
claim("L1 for n <= 4, xi^4 = t^4 and the moving leg is invisible in the congruence", ok_small)
print()

# L2 to L4 -------------------------------------------------------------------------------------------
summary = []
ok_term = ok_bound = ok_orders = ok_gamma = ok_ident = ok_inv = ok_func = ok_D = True
for n in range(2, 13):
    D = 6 * n + 40
    R = Ring(n, D)
    R2 = Ring(n, D + 32)
    maxsteps = 0
    for trial in range(25):
        zeta = 2 if (n not in (6, 9, 12) or trial % 2 == 0) else (rand_A(n) | 2)
        k = rand_k(R)
        Z, Gamma, steps, orders = normal_form(R, k, zeta)
        maxsteps = max(maxsteps, steps)
        ok_bound &= steps <= math.ceil(math.log2(n))
        ok_orders &= all(orders[i] >= 2 ** i for i in range(len(orders)))
        # Gamma in H1^xi and k phi_xi(Gamma) = Gamma n-(Z)
        _, remG = R.wdiv(Gamma[1][0], apow(zeta, 4, n))
        ok_gamma &= remG == 0
        lhs = mmul(R, k, phi_xi(R, Gamma, zeta))
        rhs = mmul(R, Gamma, nminus(Z))
        # compare below the precision lost in the divisions (the top 2n + 8 coefficients are not compared)
        cut = R.from_coeffs([R.CM] * (D - 2 * n - 8))
        ok_ident &= all((lhs[i][j] ^ rhs[i][j]) & cut == 0 for i in range(2) for j in range(2))
        # D-stability
        k2 = [[R2.from_coeffs([R.coeff(x, j) for j in range(D)]) for x in row] for row in k]
        Z2, _, _, _ = normal_form(R2, k2, zeta)
        ok_D &= [R2.coeff(Z2, j) for j in range(4)] == [R.coeff(Z, j) for j in range(4)]
        # invariance
        if trial < 10:
            gam = rand_H1(R, zeta)
            kk = mmul(R, mmul(R, minv(R, gam), nminus(Z)), phi_xi(R, gam, zeta))
            Zk, _, _, _ = normal_form(R, kk, zeta)
            ok_inv &= [R.coeff(Zk, j) for j in range(4)] == [R.coeff(Z, j) for j in range(4)]
        # functoriality
        if trial < 6:
            for m in range(2, n):
                Rm = Ring(m, D)
                km = [[Rm.from_coeffs([R.coeff(x, j) & ((1 << m) - 1) for j in range(D)]) for x in row] for row in k]
                Zm, _, _, _ = normal_form(Rm, km, zeta & ((1 << m) - 1))
                ok_func &= [Rm.coeff(Zm, j) for j in range(4)] == [R.coeff(Z, j) & ((1 << m) - 1) for j in range(4)]
    summary.append((n, maxsteps))
print("    (n, largest number of steps) :", summary)
claim("L2 the iteration stops after at most ceil(log2 n) steps, n = 2..12 (the bound is attained)", ok_bound and
      all(ms == math.ceil(math.log2(nn)) for nn, ms in summary))
claim("L2 the i-th factor g_i is 1 modulo eps^(2^i)", ok_orders)
claim("L2 Gamma lies in H1^xi and k phi_xi(Gamma) = Gamma n-(Z) exactly (below the truncation)", ok_gamma and ok_ident)
claim("L2 the normal form is unchanged when the truncation degree is raised by 32", ok_D)
claim("L3 the normal form is invariant under H1^xi (gamma = 1 modulo eps)", ok_inv)
claim("L4 the normal form is functorial: reduced modulo eps^m it is the normal form of k modulo eps^m", ok_func)
print()

# L5 -------------------------------------------------------------------------------------------------
R = Ring(8, 80)
Z5, _, steps5, _ = normal_form(R, nminus(2), 2)
claim("L5 over F_2[eps]/(eps^8) the normal form of n-(eps) is eps itself: the coordinate survives on a non-perfect base",
      Z5 == 2, f"steps {steps5}")
print()
print(f"checks: {NCHECK[0]}, failing: {len(FAILS)}")
print(f"runtime {time.time() - T_START:.1f} s")
if FAILS:
    print("FAILING:", FAILS)
    raise SystemExit(1)
print("ALL HOLD")
