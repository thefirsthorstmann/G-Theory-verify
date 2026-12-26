#!/usr/bin/env python3
"""The walk's lattice at level 7 compared with the split mu-ordinary lattice, by direct computation
(24 December 2026).

The program decides by direct computation whether the walk's lattice at level 7 is isomorphic to (Lambda_0, pi^mu),
and exhibits the change of basis g with g^-1 W sigma(g) = pi^mu over the smallest ring where it exists, every
iteration with a stated contraction or a termination (Proposition 13.2.10(ii) to (iv), Proposition 13.2.11).

Builds on section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py (the walk W = Y1 sigma_c(Y1), the Frobenius sigma = sigma_(c^2) of the letter; its prefix is executed
up to "Z7INV = kz(-4)", as section_13_2_theorem_13_2_2_the_special_fibre_the_bound_through_gl4_and_the_canonical_lift_in_the_open_cell.py and section_13_2_proposition_13_2_4_the_walks_cell_the_jet_tangent_spaces_and_the_finite_order_comparison.py do) and section_13_2_theorem_13_2_2_the_special_fibre_the_bound_through_gl4_and_the_canonical_lift_in_the_open_cell.py D3 (Theorem 13.2.2: tr V = -5/8 and the integral slope
projections, with r = root of -231, r = 5 modulo 128).

Pinned, all exact (J1 to J3 in Q(zeta_28); J4 to J7 in the finite rings O_P / 2^M, M = 64, which are exact quotients of
the completions O_P = W(F_8)[i] at the two places over 2; J8 and J9 in Z_2[i] / 2^M, W(F_16)[i] / 2^14 and
W(F_4096)[i] / 2^14; every congruence is checked at a stated order below the working precision):
- J1. For both letters, all eight third turns and all six starting units (96 cases), V = W sigma(W) sigma^2(W)
  has determinant 1 and trace -5/8, so its characteristic polynomial is x^2 + (5/8) x + 1 and its roots are
  alpha, beta = (-5 +- r)/16 with r^2 = -231.
- J2. At both places W sigma(W) has elementary divisors pi^4 and pi^-4 (position (4, -4)); equivalently the lower
  right entry of k = k2 sigma(k1), for W = k1 pi^mu k2, is a unit, which is the condition under which the forward
  and backward contractions of Proposition 13.2.11 apply.
- J3. tr V differs from each of the four numbers zeta pi^6 + zeta^-1 pi^-6 (zeta in {1, i, -1, -i}), namely
  -63i/8, 65/8, 63i/8, -65/8; so alpha / pi^6 is not a root of unity of Q_2(i), and (Lambda_0, W) is not isomorphic
  to (Lambda_0, pi^mu) over W(F_(8^m))[i] for any m >= 1.
- J4. The local models: O_P / 2^M (M = 64) with zeta_7 -> x, x^3 - eta x^2 + eta-bar x - 1 = 0, i -> y; the image
  of zeta_28 is -y x^2; Phi_28 maps to 0; sigma_9 is x -> x^2 and sigma_25 is x -> x^4; for every case the image of
  8V computed from K agrees with i W' sigma(W') sigma^2(W') computed locally (W' = pi^2 W).
- J5. The forward iteration v -> W sigma(v) and the backward iteration v -> sigma^-1(W^-1 v) on primitive vectors
  converge to the two slope lines; the line distance v(det(v_n, v_(n+1))) grows by exactly 4 at every step until
  the precision is reached (the contraction |pi|^4 of Proposition 13.2.11), and after ten steps the iterates agree with
  the lines of Pi_- (forward) and Pi_+ (backward) of section_13_2_theorem_13_2_2_the_special_fibre_the_bound_through_gl4_and_the_canonical_lift_in_the_open_cell.py to the order of their last step.
- J6. Pi_+ is an idempotent of trace 1 with Pi_+ W = W sigma(Pi_+); h0 = (e1 | e2) from primitive columns of Pi_+ and
  Pi_- lies in GL_2(O_P), and h0^-1 W' sigma(h0) is diagonal modulo 2^30, pi^2 diag(a1, a2) with v(a1) = 2,
  v(a2) = -2, and N(a1) = alpha, N(a2) = beta (N = product over sigma^0..sigma^2).
- J7. With rho = alpha^(1/3) in Q_2 (rho = 2 rho0, rho0 = ((r - 5)/128)^(1/3), computed as the exact power
  u^e with 3e = 1 modulo 2^(M-2)), Hilbert 90 for the cyclic cubic extension gives s1, s2 in O_P^x with
  sigma(s_j)/s_j = v_j, and g_P = h0 diag(s1, s2) satisfies g_P^-1 W sigma(g_P) = diag(rho, rho^-1) modulo 2^30
  (pi^60), in all 192 cases: the walk is isomorphic over W(F_8)[i] to the constant shtuka diag(rho, rho^-1).
- J8. gamma = pi^2 / rho = i / rho0 lies in Z_2[i]^x, and alpha/8 = rho0 = 3 modulo 8; hence v_pi(gamma - 1) = 1,
  v_pi(gamma^2 - 1) = 2 and v_pi(gamma^(2^k) - 1) = 2k + 4 for k >= 2 (checked to k = 27), so the order R_n of gamma
  modulo pi^n is 1, 2 for n = 1, 2, is 4 for 3 <= n <= 8, and is 2^ceil((n - 4)/2) for n >= 8 (checked to n = 40):
  it doubles every two orders of pi. A solution s of Frob(s) = gamma s is computed modulo pi^8 in W(F_16)[i] by
  Artin-Schreier steps (each step solves y^2 + y = c in F_16 by a finite search); s modulo pi^n is fixed by
  Frob^(R_n) and not by Frob^(R_n/2) for n = 1..8; the equation for the digit at order 9 has no root in F_16, as
  R_9 = 8 predicts.
- J9. In W(F_4096)[i] = O_P (x) W(F_16) (coefficients modulo 2^14), g = g_P diag(s, s^-1) for letter 3 and
  g = g_P diag(s^-1, s) for letter 5 (whose Frobenius is Frob^-1) satisfy g^-1 W sigma(g) = pi^mu modulo pi^8 in all
  192 cases; one such g is printed modulo pi^4. Control: with s replaced by 1 the congruence fails already at order 5,
  since v_pi(4 i rho0 + 4) = 5.

Not read (precision rule): -231 = -3 * 7 * 11, the trace -5/8 and the doubling of R_n are pinned and not read; 8 alpha is a
root of y^2 + 5y + 64, noted, not read.

READING, open (may or may not be physics in terms of our current understanding): none in this program.
"""
import contextlib
import io
import pathlib
import time
from fractions import Fraction
from math import gcd

T_START = time.time()
HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE / "section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py"
TEXT = SRC.read_text(encoding="utf-8")
CUT = TEXT.index("Z7INV = kz(-4)")
NS = {"__name__": "op2_a_prefix"}
BUF = io.StringIO()
with contextlib.redirect_stdout(BUF):
    exec(compile(TEXT[:CUT], str(SRC), "exec"), NS)

FAILS = []
NCHECK = [0]


def claim(tag, ok, detail=""):
    NCHECK[0] += 1
    print(("HOLD  " if ok else "FAIL  ") + tag + (("  [" + detail + "]") if detail else ""))
    if not ok:
        FAILS.append(tag)


print("Proposition 13.2.10: the walk's lattice at level 7 against the split mu-ordinary lattice, by direct computation")
print("section_13_2_proposition_13_2_3_the_walk_at_level_7_as_a_point_of_the_two_legged_special_fibre.py prefix executed; lines containing FAIL in its output:", BUF.getvalue().count("FAIL"))
print()

K, vP, mm, mdet, msig, Ez, position = (NS[k] for k in ("K", "vP", "mm", "mdet", "msig", "Ez", "position"))
TURNS, LETTERS, ONE, ZERO, I, PI = NS["TURNS"], NS["LETTERS"], NS["ONE"], NS["ZERO"], NS["I"], NS["PI"]

# ---------------------------------------------------------------------------------------------------
# J1 to J3: exact, in Q(zeta_28)
# ---------------------------------------------------------------------------------------------------
CASES = []
for b, (c, n) in LETTERS.items():
    c2, c4 = (c * c) % 28, (c ** 4) % 28
    for ti, t in enumerate(TURNS):
        for a0 in range(1, 7):
            Y1 = mm(t["F"], Ez(a0))
            W = mm(Y1, msig(Y1, c))
            W2 = mm(W, msig(W, c2))
            V = mm(W2, msig(W, c4))
            CASES.append(dict(b=b, c=c, c2=c2, signs=t["signs"], a0=a0, W=W, W2=W2, V=V))

TR = [K.add(cs["V"][0][0], cs["V"][1][1]) for cs in CASES]
MINUS58 = K.scal(Fraction(-5, 8), ONE)
claim("J1 det V = 1 and tr V = -5/8 in all 96 cases",
      all(mdet(cs["V"]) == ONE for cs in CASES) and all(tr == MINUS58 for tr in TR), f"{len(CASES)} cases")
claim("J1 the discriminant of x^2 + (5/8) x + 1 is (25 - 256)/64 = -231/64", Fraction(25, 64) - 4 == Fraction(-231, 64))

pos_ok = True
tally = {}
for cs in CASES:
    for plus in (True, False):
        p, d = position(cs["W2"], plus)
        tally[p] = tally.get(p, 0) + 1
        pos_ok &= (p == (4, -4))
claim("J2 W sigma(W) has elementary divisors pi^4, pi^-4 at both places (lower right entry of k a unit)", pos_ok,
      str(tally))


def kpow(x, e):
    r = ONE
    for _ in range(e):
        r = K.mul(r, x)
    return r


PI6 = kpow(PI, 6)
PI6INV = K.inv(PI6)
roots_of_unity = [ONE, I, K.neg(ONE), K.neg(I)]
targets = []
for zeta in roots_of_unity:
    targets.append(K.add(K.mul(zeta, PI6), K.mul(K.inv(zeta), PI6INV)))
expected = [K.scal(Fraction(-63, 8), I), K.scal(Fraction(65, 8), ONE), K.scal(Fraction(63, 8), I),
            K.scal(Fraction(-65, 8), ONE)]
claim("J3 zeta pi^6 + zeta^-1 pi^-6 = -63i/8, 65/8, 63i/8, -65/8 for zeta = 1, i, -1, -i", targets == expected)
claim("J3 tr V = -5/8 equals none of them: alpha/pi^6 is not a root of unity of Q_2(i)",
      all(MINUS58 != tg for tg in targets))
print()

# ---------------------------------------------------------------------------------------------------
# J4: the local models O_P / 2^M
# ---------------------------------------------------------------------------------------------------
M = 64
MODB = 1 << (M + 24)          # working modulus for the embedding (room for denominators)


def hensel_eta(start, mod):
    eta = start
    for _ in range(80):
        f = eta * eta + eta + 2
        fp = 2 * eta + 1
        eta = (eta - f * pow(fp, -1, mod)) % mod
    assert (eta * eta + eta + 2) % mod == 0
    return eta


_LOC_CACHE = {}


def get_loc(plus, m):
    key = (plus, m)
    if key not in _LOC_CACHE:
        _LOC_CACHE[key] = Loc(plus, m)
    return _LOC_CACHE[key]


class Loc:
    """O_P / 2^m with Z/2^m-basis x^a y^b (a < 3, b < 2); x = zeta_7, y = i; f(x) = x^3 - eta x^2 + etab x - 1."""

    def __init__(self, plus, m):
        self.m = m
        self.mod = 1 << m
        eta = hensel_eta(0 if plus else 1, self.mod)
        etab = (-1 - eta) % self.mod
        self.eta, self.etab = eta, etab
        # x^3 = eta x^2 - etab x + 1
        self.x3 = [1 % self.mod, (-etab) % self.mod, eta % self.mod]
        self.plus = plus

    def polmul(self, p, q):
        """product of two polynomials in x of degree < 3, reduced modulo f."""
        c = [0] * 5
        for i_, a in enumerate(p):
            if a:
                for j_, b_ in enumerate(q):
                    if b_:
                        c[i_ + j_] += a * b_
        for k in (4, 3):
            a = c[k]
            if a:
                c[k] = 0
                for j_ in range(3):
                    c[k - 3 + j_] += a * self.x3[j_]
        return [v % self.mod for v in c[:3]]

    def mul(self, u, v):
        a0, a1 = u[:3], u[3:]
        b0, b1 = v[:3], v[3:]
        r0 = self.polmul(a0, b0)
        r1 = self.polmul(a1, b1)
        s0 = self.polmul(a0, b1)
        s1 = self.polmul(a1, b0)
        return [(r0[k] - r1[k]) % self.mod for k in range(3)] + [(s0[k] + s1[k]) % self.mod for k in range(3)]

    def add(self, u, v):
        return [(a + b_) % self.mod for a, b_ in zip(u, v)]

    def sub(self, u, v):
        return [(a - b_) % self.mod for a, b_ in zip(u, v)]

    def scal(self, n, u):
        return [(n * a) % self.mod for a in u]

    def one(self):
        return [1, 0, 0, 0, 0, 0]

    def zero(self):
        return [0] * 6

    def const(self, a, b_=0):
        return [a % self.mod, 0, 0, b_ % self.mod, 0, 0]

    def X(self):
        return [0, 1, 0, 0, 0, 0]

    def Y(self):
        return [0, 0, 0, 1, 0, 0]

    def pw(self, u, e):
        r = self.one()
        base = u
        while e:
            if e & 1:
                r = self.mul(r, base)
            base = self.mul(base, base)
            e >>= 1
        return r

    def xpow_poly(self, k):
        p = [1, 0, 0]
        xx = [0, 1, 0]
        for _ in range(k % 7):
            p = self.polmul(p, xx)
        return p

    def frob(self, u, k):
        """x -> x^k (k = 2: sigma_9; k = 4: sigma_25), y -> y."""
        imgs = [self.xpow_poly(k * j) for j in range(3)]
        out = [0] * 6
        for half in (0, 1):
            for j in range(3):
                a = u[3 * half + j]
                if a:
                    for t_ in range(3):
                        out[3 * half + t_] = (out[3 * half + t_] + a * imgs[j][t_]) % self.mod
        return out

    def residue(self, u):
        """u modulo pi, as a polynomial over F_2 in x of degree < 3 (y = 1 modulo pi)."""
        return tuple((u[k] + u[3 + k]) % 2 for k in range(3))

    def div_pi(self, u):
        """exact division by pi = 1 + y; requires u divisible by pi; one bit of 2-adic precision is lost."""
        a, b_ = u[:3], u[3:]
        assert all((a[k] - b_[k]) % 2 == 0 for k in range(3))
        A = [((a[k] + b_[k]) // 1) for k in range(3)]
        B = [((b_[k] - a[k]) // 1) for k in range(3)]
        assert all(x_ % 2 == 0 for x_ in A + B)
        return [(x_ // 2) % self.mod for x_ in A] + [(x_ // 2) % self.mod for x_ in B]

    def val(self, u, cap=None):
        """pi-adic valuation of u, capped at 2m - 2 (the working precision)."""
        cap = 2 * self.m - 2 if cap is None else cap
        v = 0
        w = list(u)
        while v < cap:
            if any(w):
                if any((w[k] - w[3 + k]) % 2 for k in range(3)):
                    return v
                w = self.div_pi(w)
                v += 1
            else:
                return cap
        return cap

    def inv_unit(self, u):
        res = self.residue(u)
        assert any(res)
        # inverse in F_8 = F_2[x]/(f mod 2) by search
        fbar = [self.x3[k] % 2 for k in range(3)]

        def pm2(p, q):
            c = [0] * 5
            for i_, a in enumerate(p):
                for j_, b_ in enumerate(q):
                    c[i_ + j_] ^= (a & b_)
            for k in (4, 3):
                if c[k]:
                    c[k] = 0
                    for j_ in range(3):
                        c[k - 3 + j_] ^= fbar[j_]
            return tuple(c[:3])
        inv = None
        for cand in range(1, 8):
            q = (cand & 1, (cand >> 1) & 1, (cand >> 2) & 1)
            if pm2(res, q) == (1, 0, 0):
                inv = q
        w = [inv[0], inv[1], inv[2], 0, 0, 0]
        two = self.const(2)
        for _ in range(8):
            w = self.mul(w, self.sub(two, self.mul(u, w)))
        assert self.mul(u, w) == self.one()
        return w

    def reduce_to(self, u, m2):
        return [a % (1 << m2) for a in u]


def m2mul(L, A, B):
    return [[L.add(L.mul(A[r][0], B[0][c_]), L.mul(A[r][1], B[1][c_])) for c_ in range(2)] for r in range(2)]


def m2frob(L, A, k):
    return [[L.frob(x_, k) for x_ in row] for row in A]


def m2det(L, A):
    return L.sub(L.mul(A[0][0], A[1][1]), L.mul(A[0][1], A[1][0]))


def m2adj(L, A):
    return [[A[1][1], L.sub(L.zero(), A[0][1])], [L.sub(L.zero(), A[1][0]), A[0][0]]]


def m2scal(L, s, A):
    return [[L.mul(s, x_) for x_ in row] for row in A]


def to_loc(L, a):
    """image of a P-integral element a of K = Q(zeta_28) in L (exact; asserts integrality)."""
    D = 1
    for x_ in a:
        D = D // gcd(D, x_.denominator) * x_.denominator
    d = 0
    while D % 2 == 0:
        D //= 2
        d += 1
    Dodd = D
    big = get_loc(L.plus, L.m + d + 4)
    zimg = big.mul(big.const(-1), big.mul(big.Y(), [big.xpow_poly(2)[0], big.xpow_poly(2)[1], big.xpow_poly(2)[2], 0, 0, 0]))
    acc = big.zero()
    zp = big.one()
    for k in range(12):
        num = a[k] * (Dodd << d)
        assert num.denominator == 1
        acc = big.add(acc, big.scal(int(num), zp))
        zp = big.mul(zp, zimg)
    assert all(v % (1 << d) == 0 for v in acc)
    acc = [(v >> d) % L.mod for v in acc]
    return L.scal(pow(Dodd, -1, L.mod), acc)


# consistency of the embedding
for plus in (True, False):
    L = Loc(plus, M)
    xx = [0, 1, 0, 0, 0, 0]
    x7 = L.pw(xx, 7)
    eta_img = L.add(L.add(xx, L.pw(xx, 2)), L.pw(xx, 4))
    claim(f"J4 {'P+' if plus else 'P-'}: x^7 = 1, x + x^2 + x^4 = eta, v_2(eta) = {1 if plus else 0}",
          x7 == L.one() and eta_img == L.const(L.eta) and ((L.eta % 2 == 0) == plus))
    zimg = L.mul(L.const(-1), L.mul(L.Y(), [L.xpow_poly(2)[0], L.xpow_poly(2)[1], L.xpow_poly(2)[2], 0, 0, 0]))
    # Phi_28(z) = z^12 - z^10 + z^8 - z^6 + z^4 - z^2 + 1
    phi = L.zero()
    for k, cf in enumerate([1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1]):
        if cf:
            phi = L.add(phi, L.scal(cf, L.pw(zimg, k)))
    claim(f"J4 {'P+' if plus else 'P-'}: the image -y x^2 of zeta_28 is a root of Phi_28, and zeta_28^7 = y",
          phi == L.zero() and L.pw(zimg, 7) == L.Y())
    # sigma_9 and sigma_25 against x -> x^2, x^4
    test = to_loc(L, K.add(K.zp(3), K.scal(3, K.zp(10))))
    img9 = to_loc(L, K.sigma(K.add(K.zp(3), K.scal(3, K.zp(10))), 9))
    img25 = to_loc(L, K.sigma(K.add(K.zp(3), K.scal(3, K.zp(10))), 25))
    claim(f"J4 {'P+' if plus else 'P-'}: sigma_9 acts as x -> x^2 and sigma_25 as x -> x^4 on the image",
          L.frob(test, 2) == img9 and L.frob(test, 4) == img25)
print()

# ---------------------------------------------------------------------------------------------------
# r = root of -231 (r = 5 mod 128), alpha, beta, rho
# ---------------------------------------------------------------------------------------------------
RMOD = 1 << (M + 40)
r = 5
k_ = 8
while k_ < M + 40:
    if (r * r + 231) % (1 << (k_ + 1)) != 0:
        r += 1 << (k_ - 1)
    k_ += 1
r %= RMOD
assert (r * r + 231) % RMOD == 0 and r % 128 == 5
MOD = 1 << M
pi6alpha = (5 - r) // 2          # pi^6 alpha = i (5 - r)/2
pi6beta = (5 + r) // 2           # pi^6 beta = i (5 + r)/2
assert (5 - r) % 2 == 0
u_alpha8 = ((r - 5) // 128) % MOD  # alpha / 8
assert (r - 5) % 128 == 0 and u_alpha8 % 2 == 1
E3 = pow(3, -1, 1 << (M - 2))
rho0 = pow(u_alpha8, E3, MOD)
print(f"    r = root of -231 = {r % (1 << 20)} modulo 2^20; rho0 = {rho0 % (1 << 20)} modulo 2^20")
claim("J7 rho0^3 = alpha/8 = (r - 5)/128 modulo 2^M, so rho = 2 rho0 is the cube root of alpha in Q_2",
      pow(rho0, 3, MOD) == u_alpha8, f"rho0 = {rho0 % 1024} mod 2^10, alpha/8 = {u_alpha8 % 1024} mod 2^10")
print()

# ---------------------------------------------------------------------------------------------------
# J5 to J7 in the local models, all 96 cases, both places
# ---------------------------------------------------------------------------------------------------
MCHK = 30     # congruences are checked modulo 2^MCHK (pi^(2 MCHK))
stats = dict(embed=0, lim=0, contr_fwd=set(), contr_bwd=set(), proj=0, diag=0, norms=0, hilb=0, final=0, steps=[])
example = None
PI2_K = K.mul(PI, PI)
for cs in CASES:
    kfrob = 2 if cs["c2"] == 9 else 4
    kinv = 4 if kfrob == 2 else 2
    for plus in (True, False):
        L = get_loc(plus, M)
        Wp = [[to_loc(L, K.mul(PI2_K, x_)) for x_ in row] for row in cs["W"]]        # W' = pi^2 W
        V8_K = [[to_loc(L, K.scal(8, x_)) for x_ in row] for row in cs["V"]]
        V8_loc = m2scal(L, L.Y(), m2mul(L, m2mul(L, Wp, m2frob(L, Wp, kfrob)), m2frob(L, m2frob(L, Wp, kfrob), kfrob)))
        if V8_K == V8_loc:
            stats["embed"] += 1
        # projections
        rr = L.const(r)
        rinv = L.inv_unit(rr)
        eightbeta = L.const((-5 - r) // 2)
        Pp = [[L.mul(L.sub(V8_loc[i_][j_], eightbeta if i_ == j_ else L.zero()), rinv) for j_ in range(2)]
              for i_ in range(2)]
        Pm = [[L.sub(L.one() if i_ == j_ else L.zero(), Pp[i_][j_]) for j_ in range(2)] for i_ in range(2)]
        idem = m2mul(L, Pp, Pp) == Pp and m2mul(L, Pp, Pm) == [[L.zero()] * 2] * 2
        comm = m2mul(L, Pp, Wp) == m2mul(L, Wp, m2frob(L, Pp, kfrob))
        trace1 = L.add(Pp[0][0], Pp[1][1]) == L.one()
        if idem and comm and trace1:
            stats["proj"] += 1
        # primitive columns
        def primcol(P):
            for j_ in range(2):
                col = [P[0][j_], P[1][j_]]
                if any(L.residue(x_) != (0, 0, 0) for x_ in col):
                    return col
            return None
        e1, e2 = primcol(Pp), primcol(Pm)
        h0 = [[e1[0], e2[0]], [e1[1], e2[1]]]
        dh = m2det(L, h0)
        unit_h0 = L.residue(dh) != (0, 0, 0)
        dhinv = L.inv_unit(dh)
        h0inv = m2scal(L, dhinv, m2adj(L, h0))
        Dp = m2mul(L, m2mul(L, h0inv, Wp), m2frob(L, h0, kfrob))
        offd = L.reduce_to(Dp[0][1], MCHK) == [0] * 6 and L.reduce_to(Dp[1][0], MCHK) == [0] * 6
        v11, v22 = L.val(Dp[0][0]), L.val(Dp[1][1])
        if unit_h0 and offd and (v11, v22) == (4, 0):
            stats["diag"] += 1

        def norm3(u):
            return L.mul(L.mul(u, L.frob(u, kfrob)), L.frob(L.frob(u, kfrob), kfrob))
        n11 = norm3(Dp[0][0])          # = pi^6 N(a1) = pi^6 alpha = i (5 - r)/2
        n22 = norm3(Dp[1][1])          # = pi^6 N(a2) = pi^6 beta = i (5 + r)/2
        okn = (L.reduce_to(n11, MCHK) == L.reduce_to(L.const(0, pi6alpha), MCHK) and
               L.reduce_to(n22, MCHK) == L.reduce_to(L.const(0, pi6beta), MCHK))
        if okn:
            stats["norms"] += 1
        # forward and backward contractions on lines
        def prim(v):
            # divide by the largest power of pi dividing both entries (the vector is then primitive)
            while L.residue(v[0]) == (0, 0, 0) and L.residue(v[1]) == (0, 0, 0) and (any(v[0]) or any(v[1])):
                v = [L.div_pi(v[0]), L.div_pi(v[1])]
            return v

        def linedist(v, w):
            return L.val(L.sub(L.mul(v[0], w[1]), L.mul(v[1], w[0])), cap=2 * MCHK)
        Wadj = m2adj(L, Wp)
        v = [L.one(), L.one()]
        dists = []
        for it in range(10):
            w = prim([L.add(L.mul(Wp[0][0], L.frob(v[0], kfrob)), L.mul(Wp[0][1], L.frob(v[1], kfrob))),
                      L.add(L.mul(Wp[1][0], L.frob(v[0], kfrob)), L.mul(Wp[1][1], L.frob(v[1], kfrob)))])
            dists.append(linedist(v, w))
            v = w
        fwd_lim = v
        incr = [dists[k + 1] - dists[k] for k in range(len(dists) - 1) if dists[k + 1] < 2 * MCHK]
        stats["contr_fwd"].add(tuple(sorted(set(incr))))
        v = [L.one(), L.zero()]
        distsb = []
        for it in range(10):
            u0 = L.add(L.mul(Wadj[0][0], v[0]), L.mul(Wadj[0][1], v[1]))
            u1 = L.add(L.mul(Wadj[1][0], v[0]), L.mul(Wadj[1][1], v[1]))
            w = prim([L.frob(u0, kinv), L.frob(u1, kinv)])
            distsb.append(linedist(v, w))
            v = w
        bwd_lim = v
        incrb = [distsb[k + 1] - distsb[k] for k in range(len(distsb) - 1) if distsb[k + 1] < 2 * MCHK]
        stats["contr_bwd"].add(tuple(sorted(set(incrb))))
        same_lines = linedist(fwd_lim, e2) >= dists[-1] and linedist(bwd_lim, e1) >= distsb[-1]
        if same_lines:
            stats["lim"] += 1
        # Hilbert 90 and the normal form diag(rho, rho^-1)
        # D'11 = pi^4 d1 with pi^4 = -4: d1 = -D'11/4 (exact)
        assert all(x_ % 4 == 0 for x_ in Dp[0][0])
        d1 = [(-(x_ // 4)) % L.mod for x_ in Dp[0][0]]
        rho0_L = L.const(rho0)
        v1 = L.mul(L.mul(L.const(0, -1), rho0_L), L.inv_unit(d1))           # -i rho0 / d1
        v2 = L.mul(L.const(0, 1), L.inv_unit(L.mul(rho0_L, Dp[1][1])))       # i / (rho0 D'22)

        def hilbert90(vv):
            for cand in ([1, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0], [1, 1, 0, 0, 0, 0],
                         [0, 1, 1, 0, 0, 0], [1, 0, 1, 0, 0, 0], [1, 1, 1, 0, 0, 0]):
                sx = L.frob(cand, kfrob)
                ssx = L.frob(sx, kfrob)
                vinv = L.inv_unit(vv)
                svinv = L.inv_unit(L.frob(vv, kfrob))
                s = L.add(L.add(cand, L.mul(sx, vinv)), L.mul(ssx, L.mul(vinv, svinv)))
                if L.residue(s) != (0, 0, 0):
                    return s, cand
            return None, None
        s1, x1 = hilbert90(v1)
        s2, x2 = hilbert90(v2)
        okh = (L.reduce_to(L.frob(s1, kfrob), MCHK) == L.reduce_to(L.mul(v1, s1), MCHK) and
               L.reduce_to(L.frob(s2, kfrob), MCHK) == L.reduce_to(L.mul(v2, s2), MCHK))
        if okh:
            stats["hilb"] += 1
        gP = [[L.mul(h0[0][0], s1), L.mul(h0[0][1], s2)], [L.mul(h0[1][0], s1), L.mul(h0[1][1], s2)]]
        gPinv = m2scal(L, L.inv_unit(m2det(L, gP)), m2adj(L, gP))
        F = m2mul(L, m2mul(L, gPinv, Wp), m2frob(L, gP, kfrob))
        target = [[L.const(0, 4 * rho0), L.zero()], [L.zero(), L.mul(L.const(0, 1), L.inv_unit(rho0_L))]]
        okf = all(L.reduce_to(F[i_][j_], MCHK) == L.reduce_to(target[i_][j_], MCHK) for i_ in range(2)
                  for j_ in range(2))
        if okf:
            stats["final"] += 1
        cs.setdefault("loc", {})[plus] = dict(
            gP=[[L.reduce_to(x_, 14) for x_ in row] for row in gP],
            Wp=[[L.reduce_to(x_, 14) for x_ in row] for row in Wp],
            detinv=L.reduce_to(L.inv_unit(m2det(L, gP)), 14), kfrob=kfrob)
        if example is None and plus and cs["b"] == 3:
            example = dict(signs=cs["signs"], a0=cs["a0"], gP=[[L.reduce_to(x_, 3) for x_ in row] for row in gP],
                           x1=x1, x2=x2, dists=dists[:6], distsb=distsb[:6])

NC = 2 * len(CASES)
claim("J4 for every case and both places, 8V from K equals i W' sigma(W') sigma^2(W') computed locally",
      stats["embed"] == NC, f"{stats['embed']}/{NC}")
claim("J5 forward iteration: the line distance grows by exactly 4 at every step", stats["contr_fwd"] == {(4,)},
      str(stats["contr_fwd"]))
claim("J5 backward iteration (sigma^-1, W^-1): the line distance grows by exactly 4 at every step",
      stats["contr_bwd"] == {(4,)}, str(stats["contr_bwd"]))
claim("J5 the tenth iterates lie within their last step of the lines of Pi_- (forward) and Pi_+ (backward)",
      stats["lim"] == NC, f"{stats['lim']}/{NC}")
claim("J6 Pi_+ is an idempotent of trace 1 with Pi_+ W' = W' sigma(Pi_+)", stats["proj"] == NC, f"{stats['proj']}/{NC}")
claim("J6 h0 in GL_2(O_P) and h0^-1 W' sigma(h0) = diag(pi^4 d1, unit) modulo 2^MCHK", stats["diag"] == NC,
      f"{stats['diag']}/{NC}")
claim("J6 N(pi^2 a1) = pi^6 alpha and N(pi^2 a2) = pi^6 beta modulo 2^MCHK", stats["norms"] == NC,
      f"{stats['norms']}/{NC}")
claim("J7 Hilbert 90: sigma(s_j) = v_j s_j with s_j units, both lines", stats["hilb"] == NC, f"{stats['hilb']}/{NC}")
claim("J7 g_P^-1 W sigma(g_P) = diag(rho, rho^-1) modulo 2^MCHK (pi^(2 MCHK)) in every case", stats["final"] == NC,
      f"{stats['final']}/{NC}, MCHK = {MCHK}")
print("    example (letter 3, P+, signs", example["signs"], "unit", example["a0"], "): g_P modulo 2^3 in the basis "
      "x^a y^b (a<3, b<2):")
for row in example["gP"]:
    print("      ", row)
print("    forward line distances", example["dists"], " backward", example["distsb"])
print()

# ---------------------------------------------------------------------------------------------------
# J8: gamma = i / rho0 in Z_2[i]; orders modulo pi^n; Lang in W(F_16)[i] / pi^n
# ---------------------------------------------------------------------------------------------------
NG = 2 * MCHK


class Gauss:
    """Z_2[i] / 2^m: pairs (a, b) = a + b i."""

    def __init__(self, m):
        self.mod = 1 << m

    def mul(self, u, v):
        return ((u[0] * v[0] - u[1] * v[1]) % self.mod, (u[0] * v[1] + u[1] * v[0]) % self.mod)

    def val(self, u, cap):
        a, b_ = u
        v = 0
        while v < cap:
            if a % self.mod == 0 and b_ % self.mod == 0:
                return cap
            if (a - b_) % 2:
                return v
            a, b_ = ((a + b_) // 2) % self.mod, ((b_ - a) // 2) % self.mod
            v += 1
        return cap


G = Gauss(M)
rho0inv = pow(rho0, -1, MOD)
gamma = (0, rho0inv)                        # i / rho0
claim("J8 gamma^4 is not 1 (gamma is not a root of unity of Q_2(i)), since rho0 is not +-1",
      G.val((G.mul(G.mul(gamma, gamma), G.mul(gamma, gamma))[0] - 1, G.mul(G.mul(gamma, gamma), G.mul(gamma, gamma))[1]), NG) < NG
      and rho0 not in (1, MOD - 1))
vals_k = []
g_ = gamma
for k in range(0, 40):
    vals_k.append(G.val(((g_[0] - 1) % MOD, g_[1]), NG))
    g_ = G.mul(g_, g_)
Rn = {}
for nn in range(1, 41):
    kk = next(k for k in range(40) if vals_k[k] >= nn)
    Rn[nn] = 2 ** kk
print("    v_pi(gamma^(2^k) - 1), k = 0..12:", vals_k[:13])
print("    R_n = order of gamma modulo pi^n, n = 1..24:", [Rn[nn] for nn in range(1, 25)])
KTOP = (NG - 4) // 2          # beyond this the valuation reaches the cap NG of the working precision
law_v = all(vals_k[k] == 2 * k + 4 for k in range(2, KTOP)) and vals_k[:2] == [1, 2]
claim(f"J8 v_pi(gamma - 1) = 1, v_pi(gamma^2 - 1) = 2 and v_pi(gamma^(2^k) - 1) = 2k + 4 for 2 <= k < {KTOP}",
      law_v, str(vals_k[:8]))
claim("J8 the reason: alpha/8 = 3 and rho0 = 3 modulo 8, so v_2(rho0^2 + 1) = 1 and v_2(rho0^4 - 1) = 4",
      u_alpha8 % 8 == 3 and rho0 % 8 == 3 and (rho0 * rho0 + 1) % 4 == 2 and (pow(rho0, 4) - 1) % 32 == 16)
law_R = (Rn[1], Rn[2]) == (1, 2) and all(Rn[nn] == 4 for nn in range(3, 9)) and \
    all(Rn[nn] == 2 ** (-(-(nn - 4) // 2)) for nn in range(8, 41))
claim("J8 hence R_n = 1, 2 for n = 1, 2; R_n = 4 for 3 <= n <= 8; R_n = 2^ceil((n - 4)/2) for 8 <= n <= 40: the "
      "degree doubles every two orders of pi", law_R)

# W(F_16) = Z_2[w]/(F0), F0 = w^4 + w + 1 (a monic lift of an irreducible quartic over F_2); Frobenius lift by Newton.
MW = 14
MODW = 1 << MW


def wmul(p, q):
    c = [0] * 7
    for i_, a in enumerate(p):
        if a:
            for j_, b_ in enumerate(q):
                if b_:
                    c[i_ + j_] += a * b_
    for k in range(6, 3, -1):
        a = c[k]
        if a:
            c[k] = 0
            c[k - 4] -= a      # w^4 = -w - 1
            c[k - 3] -= a
    return [v % MODW for v in c[:4]]


def wadd(p, q):
    return [(a + b_) % MODW for a, b_ in zip(p, q)]


def wsub(p, q):
    return [(a - b_) % MODW for a, b_ in zip(p, q)]


def weval_F0(Xp):
    X2 = wmul(Xp, Xp)
    X4 = wmul(X2, X2)
    return wadd(wadd(X4, Xp), [1, 0, 0, 0])


def wderiv_F0(Xp):
    X2 = wmul(Xp, Xp)
    X3 = wmul(X2, Xp)
    return wadd([(4 * a) % MODW for a in X3], [1, 0, 0, 0])


def winv_unit(u):
    # inverse modulo 2 by search in F_16, then Newton
    for cand in range(1, 16):
        q = [(cand >> k) & 1 for k in range(4)]
        if [a % 2 for a in wmul(u, q)] == [1, 0, 0, 0]:
            w = q
            break
    for _ in range(6):
        w = wmul(w, wsub([2, 0, 0, 0], wmul(u, w)))
    assert wmul(u, w) == [1, 0, 0, 0]
    return w


Xf = [0, 0, 1, 0]          # w^2
for _ in range(8):
    Xf = wsub(Xf, wmul(weval_F0(Xf), winv_unit(wderiv_F0(Xf))))
assert weval_F0(Xf) == [0, 0, 0, 0]
WPOW = [[1, 0, 0, 0]]
for k in range(1, 4):
    WPOW.append(wmul(WPOW[-1], Xf))


def wfrob(p):
    out = [0, 0, 0, 0]
    for k, a in enumerate(p):
        if a:
            out = wadd(out, [(a * t_) % MODW for t_ in WPOW[k]])
    return out


# W(F_16)[i]: pairs (p, q) = p + q i
def zmul(u, v):
    return (wsub(wmul(u[0], v[0]), wmul(u[1], v[1])), wadd(wmul(u[0], v[1]), wmul(u[1], v[0])))


def zfrob(u):
    return (wfrob(u[0]), wfrob(u[1]))


def zsub(u, v):
    return (wsub(u[0], v[0]), wsub(u[1], v[1]))


def zval(u, cap):
    a, b_ = list(u[0]), list(u[1])
    v = 0
    while v < cap:
        if not any(a) and not any(b_):
            return cap
        if any((a[k] - b_[k]) % 2 for k in range(4)):
            return v
        a, b_ = ([((a[k] + b_[k]) // 2) % MODW for k in range(4)], [((b_[k] - a[k]) // 2) % MODW for k in range(4)])
        v += 1
    return cap


def zres(u):
    return tuple((u[0][k] + u[1][k]) % 2 for k in range(4))


def zdivpi(u, times):
    a, b_ = list(u[0]), list(u[1])
    for _ in range(times):
        assert not any((a[k] - b_[k]) % 2 for k in range(4))
        a, b_ = ([((a[k] + b_[k]) // 2) % MODW for k in range(4)], [((b_[k] - a[k]) // 2) % MODW for k in range(4)])
    return (a, b_)


def zinv_unit(u):
    res = zres(u)
    for cand in range(1, 16):
        q = [(cand >> k) & 1 for k in range(4)]
        if zres(zmul(u, (q, [0, 0, 0, 0]))) == (1, 0, 0, 0):
            w = (q, [0, 0, 0, 0])
            break
    two = ([2, 0, 0, 0], [0, 0, 0, 0])
    for _ in range(7):
        w = zmul(w, zsub(two, zmul(u, w)))
    assert zmul(u, w) == ([1, 0, 0, 0], [0, 0, 0, 0])
    return w


# F_16 arithmetic on residues (polynomials over F_2 modulo w^4 + w + 1), and the F_2-linear map y -> y^2 + y
def f16mul(p, q):
    c = [0] * 7
    for i_ in range(4):
        for j_ in range(4):
            c[i_ + j_] ^= p[i_] & q[j_]
    for k in range(6, 3, -1):
        if c[k]:
            c[k] = 0
            c[k - 4] ^= 1
            c[k - 3] ^= 1
    return tuple(c[:4])


def as_solve(cbar):
    for cand in range(16):
        yv = tuple((cand >> k) & 1 for k in range(4))
        if tuple(a ^ b_ for a, b_ in zip(f16mul(yv, yv), yv)) == tuple(cbar):
            return yv
    return None


def sig_pow(u, e):
    for _ in range(e):
        u = zfrob(u)
    return u


gammaW = ([0, 0, 0, 0], [rho0inv % MODW, 0, 0, 0])
NL = 2 * MW - 6
s = ([1, 0, 0, 0], [0, 0, 0, 0])
reached = 1
digits_field = []
for j in range(1, NL):
    # sigma(s) = gamma s (1 + pi^j eps) modulo pi^(j+1)
    lhs = zfrob(s)
    rhs = zmul(gammaW, s)
    err = zsub(lhs, rhs)
    ve = zval(err, NL)
    if ve >= NL:
        reached = NL
        break
    assert ve >= j
    if ve > j:
        reached = j + 1
        digits_field.append(None)
        continue
    epsj = zmul(zdivpi(err, j), zinv_unit(rhs))
    cbar = zres(epsj)
    ybar = as_solve(cbar)
    if ybar is None:
        reached = j
        break
    # s <- s (1 + pi^j y)
    piq = ([1, 0, 0, 0], [1, 0, 0, 0])
    pij = ([1, 0, 0, 0], [0, 0, 0, 0])
    for _ in range(j):
        pij = zmul(pij, piq)
    yl = (list(ybar), [0, 0, 0, 0])
    s = zmul(s, zsub(([1, 0, 0, 0], [0, 0, 0, 0]), zmul(pij, ([(-a) % MODW for a in yl[0]], [0, 0, 0, 0]))))
    yb = ybar
    yb4 = f16mul(f16mul(yb, yb), f16mul(yb, yb))
    deg = 1 if f16mul(yb, yb) == yb else (2 if yb4 == yb else 4)
    digits_field.append(deg)
    reached = j + 1
print("    Lang in W(F_16)[i]: sigma(s) = gamma s holds modulo pi^n for n =", reached,
      "; degree over F_2 of each Artin-Schreier digit:", digits_field)


okL = zval(zsub(zfrob(s), zmul(gammaW, s)), NL) >= reached
nmax = reached
AS_FAILED_AT = reached
claim("J8 the Artin-Schreier equation for the digit at order 9 has no root in F_16 (in line with R_9 = 8 > 4)",
      AS_FAILED_AT == 8 and Rn[9] == 8)
fld = []
for nn in range(1, nmax + 1):
    R = Rn[nn]
    okR = zval(zsub(sig_pow(s, R), s), NL) >= nn
    okR2 = (R == 1) or zval(zsub(sig_pow(s, R // 2), s), NL) < nn
    fld.append((nn, R, okR and okR2))
claim("J8 for n = 1..8, s modulo pi^n is fixed by sigma^(R_n) and not by sigma^(R_n/2)", all(f[2] for f in fld),
      str([(f[0], f[1]) for f in fld]))
# field of definition of s modulo pi^nmax: sigma^R(s) = s exactly when R_nmax divides R
fixed = {R: zval(zsub(sig_pow(s, R), s), NL) >= nmax for R in (1, 2, 4, 8)}
claim("J8 Lang: s modulo pi^n is reached by finitely many Artin-Schreier steps in F_16, sigma(s) = gamma s modulo pi^n",
      okL and nmax >= 6, f"n = {nmax}")
claim("J8 s modulo pi^n is fixed by sigma^(R_n) and not by sigma^(R_n/2): its field of definition is F_(2^R_n)",
      fixed[Rn[nmax]] and (Rn[nmax] == 1 or not fixed[Rn[nmax] // 2]), f"R_{nmax} = {Rn[nmax]}, {fixed}")

print()
# ---------------------------------------------------------------------------------------------------
# J9: g = g_P diag(s, s^-1) exhibited modulo pi^8 over W(F_4096)[i] = O_P (x) W(F_16)
# ---------------------------------------------------------------------------------------------------
MODT = 1 << 14


def tmul(x3, u, v):
    """product in (Z/2^14)[x, w, y]/(f(x), w^4 + w + 1, y^2 + 1); index of x^a w^b y^c is 8a + 2b + c."""
    acc = [[[0] * 3 for _ in range(7)] for _ in range(5)]
    for iu, cu in enumerate(u):
        if cu:
            a1, b1, c1 = iu // 8, (iu // 2) % 4, iu % 2
            for iv, cv in enumerate(v):
                if cv:
                    acc[a1 + iv // 8][b1 + (iv // 2) % 4][c1 + iv % 2] += cu * cv
    for a in range(5):
        for b_ in range(7):
            acc[a][b_][0] -= acc[a][b_][2]
            acc[a][b_][2] = 0
    for a in range(5):
        for b_ in (6, 5, 4):
            for c_ in (0, 1):
                t_ = acc[a][b_][c_]
                if t_:
                    acc[a][b_][c_] = 0
                    acc[a][b_ - 4][c_] -= t_
                    acc[a][b_ - 3][c_] -= t_
    for a in (4, 3):
        for b_ in range(4):
            for c_ in (0, 1):
                t_ = acc[a][b_][c_]
                if t_:
                    acc[a][b_][c_] = 0
                    for j_ in range(3):
                        acc[a - 3 + j_][b_][c_] += t_ * x3[j_]
    return [acc[idx // 8][(idx // 2) % 4][idx % 2] % MODT for idx in range(24)]


def from_loc(u):
    out = [0] * 24
    for a in range(3):
        for c_ in range(2):
            out[8 * a + c_] = u[3 * c_ + a] % MODT
    return out


def from_w(z):
    out = [0] * 24
    for b_ in range(4):
        out[2 * b_] = z[0][b_] % MODT
        out[2 * b_ + 1] = z[1][b_] % MODT
    return out


def tadd(u, v):
    return [(a + b_) % MODT for a, b_ in zip(u, v)]


def tsub(u, v):
    return [(a - b_) % MODT for a, b_ in zip(u, v)]


SINV = zinv_unit(s)
claim("J9 control: v_pi(4 i rho0 + 4) = 5, so g_P alone does not reach pi^mu modulo pi^8",
      G.val(((4) % MOD, (4 * rho0) % MOD), NG) == 5)
claim("J9 s s^-1 = 1 in W(F_16)[i] / 2^14", zmul(s, SINV) == ([1, 0, 0, 0], [0, 0, 0, 0]))
W_FROB = wfrob([0, 1, 0, 0])                  # the Frobenius lift of w
W_FROBINV = wfrob(wfrob(W_FROB))              # Frob^3 = Frob^-1 on W(F_16)
claim("J9 Frob^4 = identity on W(F_16): Frob(Frob^-1(w)) = w", wfrob(W_FROBINV) == [0, 1, 0, 0])
n_ok = 0
n_exact8 = 0
shown = None
for cs in CASES:
    for plus in (True, False):
        Lp = get_loc(plus, M)
        x3 = [v % MODT for v in Lp.x3]
        d = cs["loc"][plus]
        kfrob = d["kfrob"]
        ximg = from_loc(Lp.reduce_to([*Lp.xpow_poly(kfrob), 0, 0, 0], 14))
        wimg = from_w(((W_FROB if kfrob == 2 else W_FROBINV), [0, 0, 0, 0]))
        yimg = [0] * 24
        yimg[1] = 1
        xp = [[1] + [0] * 23]
        for _ in range(2):
            xp.append(tmul(x3, xp[-1], ximg))
        wp = [[1] + [0] * 23]
        for _ in range(3):
            wp.append(tmul(x3, wp[-1], wimg))
        IMG = []
        for idx in range(24):
            a, b_, c_ = idx // 8, (idx // 2) % 4, idx % 2
            m_ = tmul(x3, xp[a], wp[b_])
            if c_:
                m_ = tmul(x3, m_, yimg)
            IMG.append(m_)

        def tphi(u):
            out = [0] * 24
            for idx, cu in enumerate(u):
                if cu:
                    out = [(o + cu * t_) % MODT for o, t_ in zip(out, IMG[idx])]
            return out
        S1, S2 = (s, SINV) if kfrob == 2 else (SINV, s)
        S1t, S2t = from_w(S1), from_w(S2)
        gP = [[from_loc(x_) for x_ in row] for row in d["gP"]]
        Wt = [[from_loc(x_) for x_ in row] for row in d["Wp"]]
        dinv = from_loc(d["detinv"])
        g = [[tmul(x3, gP[0][0], S1t), tmul(x3, gP[0][1], S2t)], [tmul(x3, gP[1][0], S1t), tmul(x3, gP[1][1], S2t)]]
        ginv = [[tmul(x3, dinv, g[1][1]), tmul(x3, dinv, tsub([0] * 24, g[0][1]))],
                [tmul(x3, dinv, tsub([0] * 24, g[1][0])), tmul(x3, dinv, g[0][0])]]
        pg = [[tphi(x_) for x_ in row] for row in g]

        def t2(A, B):
            return [[tadd(tmul(x3, A[r_][0], B[0][c_]), tmul(x3, A[r_][1], B[1][c_])) for c_ in range(2)]
                    for r_ in range(2)]
        Fm = t2(t2(ginv, Wt), pg)
        tgt = [[[(-4) % MODT] + [0] * 23, [0] * 24], [[0] * 24, [1] + [0] * 23]]
        ok = all(all((Fm[r_][c_][idx] - tgt[r_][c_][idx]) % 16 == 0 for idx in range(24)) for r_ in range(2)
                 for c_ in range(2))
        if ok:
            n_ok += 1
        if shown is None and plus and kfrob == 2:
            shown = (cs["signs"], cs["a0"], [[[v % 4 for v in x_] for x_ in row] for row in g])
claim("J9 g^-1 W' sigma(g) = diag(pi^4, 1), i.e. g^-1 W sigma(g) = pi^mu, modulo pi^8 in all 192 cases "
      "(letter 3: g = g_P diag(s, s^-1); letter 5, sigma = Frob^-1: g = g_P diag(s^-1, s))", n_ok == 2 * len(CASES),
      f"{n_ok}/{2 * len(CASES)}")
print("    example g modulo 2^2 = pi^4 (letter 3, P+, signs", shown[0], "unit", shown[1], "); each entry lists the 24")
print("    coefficients of x^a w^b y^c (a < 3, b < 4, c < 2) in lexicographic order of (a, b, c):")
for row in shown[2]:
    for x_ in row:
        print("      ", "".join(str(v) for v in x_))

print()
print(f"checks: {NCHECK[0]}, failing: {len(FAILS)}")
print(f"runtime {time.time() - T_START:.1f} s")
if FAILS:
    print("FAILING:", FAILS)
    raise SystemExit(1)
print("ALL HOLD")
