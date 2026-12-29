"""Checks for the lemma on the tower of closed discs (27 December 2026).

Exact arithmetic only (fractions, sympy). Runtime: seconds.

The statements checked are the algebraic identities and the valuation
inequalities used in the hand proof that every function on the closed bidisc
P_r, invariant under the translations by 2^M (t, x_2) for all large M, depends
on the first coordinate only.  None of these checks replaces the proof; each
checks one displayed formula of it.

 (a) 1 + rho^p Z = (1 + rho X)^p  gives  Z = X^p + sum_{0<i<p} C(p,i) rho^(i-p) X^i,
     and every middle coefficient has positive valuation exactly when
     v(rho) < 1/(p-1)  (p = 2, 3, 5, 7; a grid of rational v(rho)).
 (b) With x = 1 + rho X and R the projection that kills x^k for 0 < k < p,
     R(X^i) = (-1)^i rho^(-i) for 0 <= i < p; and the sum of zeta^k over the
     p-th roots of unity vanishes for 0 < k < p (so R is the average over mu_p).
 (c) (p-1) sum_{j=1..J} p^-(m+j) = p^-m (1 - p^-J): the product of the bounds
     r_(m+j)^-(p-1) of the one-step traces is at most r_m^-1.
 (d) (g - 1) * (1/p) sum_{j<p} j g^j = 1 modulo 1 + g + ... + g^(p-1), and
     g^(p^l) - 1 = (g - 1)(1 + g + ... + g^(p^l - 1)).
 (e) Every coefficient of (cY + d)^n - Y^n is c^n - 1 (at Y^n) or a multiple
     of d (below), and c - 1 divides c^n - 1; the iterates of 0 under
     Y -> cY + d with d = (c - 1)/rho are (c^n - 1)/rho.
 (f) In K = Q[rho]/(rho^k - p), with the exact valuation v(rho) = 1/k < 1/(p-1):
     for random a_0, ..., a_(p-1) in K[Z], the Gauss valuation of
     sum_i a_i(P(X)) X^i equals the least Gauss valuation of the a_i
     (the basis 1, X, ..., X^(p-1) is orthonormal over K<Z>), and the trace
     R f = sum_i a_i(Z) (-1)^i rho^-i has valuation >= v(f) - (p-1)/k.
     Control: for v(rho) = 1 > 1/(p-1) (p = 3) the equality fails.
"""
from fractions import Fraction as Fr
from math import comb
import random
import sympy as sp

random.seed(20261227)
OK = True


def report(name, cond, detail=""):
    global OK
    OK = OK and bool(cond)
    print(("PASS " if cond else "FAIL ") + name + ((" : " + detail) if detail else ""))


# ---------------------------------------------------------------- (a)
X, rho, Y, c, d, g = sp.symbols("X rho Y c d g")
for p in (2, 3, 5, 7):
    Z = sp.expand(((1 + rho * X) ** p - 1) / rho ** p)
    claimed = X ** p + sum(comb(p, i) * rho ** (i - p) * X ** i for i in range(1, p))
    report("(a) expansion of Z in X, p = %d" % p, sp.simplify(Z - claimed) == 0)
    # valuations of the middle coefficients on a grid of v(rho) = a/b
    good = True
    for b in range(1, 13):
        for a in range(1, 3 * b + 1):
            v = Fr(a, b)
            vals = [Fr(1) - (p - i) * v for i in range(1, p)]  # v(C(p,i)) = 1 for 0<i<p
            all_pos = all(x > 0 for x in vals)
            if all_pos != (v < Fr(1, p - 1)):
                good = False
    for i in range(1, p):
        k = 0
        n = comb(p, i)
        while n % p == 0:
            n //= p
            k += 1
        good = good and (k == 1)
    report("(a) middle coefficients small exactly when v(rho) < 1/(p-1), p = %d" % p, good)

# ---------------------------------------------------------------- (b)
x = sp.symbols("x")
for p in (2, 3, 5, 7):
    good = True
    for i in range(p):
        e = sp.Poly(sp.expand(((x - 1) / rho) ** i), x)
        const = e.coeff_monomial(1)
        good = good and sp.simplify(const - (-1) ** i * rho ** (-i)) == 0
    report("(b) R(X^i) = (-1)^i rho^(-i) for 0 <= i < p, p = %d" % p, good)
    # sum over the p-th roots of unity of zeta^k: in Q[z]/(z^p - 1) the element
    # sum_j z^(jk) is the sum of all powers when gcd(k,p)=1; evaluated at a
    # primitive root it is 0.  Check: 1 + z^k + ... + z^((p-1)k) = 0 mod Phi_p(z).
    z = sp.symbols("z")
    Phi = sp.Poly(sum(z ** j for j in range(p)), z)
    good = True
    for k in range(1, p):
        s = sp.Poly(sum(z ** ((j * k) % p) for j in range(p)), z)
        good = good and sp.rem(s, Phi).is_zero
    report("(b) the average over mu_p kills x^k for 0 < k < p, p = %d" % p, good)

# ---------------------------------------------------------------- (c)
good = True
for p in (2, 3, 5, 7):
    for m in range(0, 6):
        for J in range(1, 12):
            lhs = (p - 1) * sum(Fr(1, p ** (m + j)) for j in range(1, J + 1))
            rhs = Fr(1, p ** m) * (1 - Fr(1, p ** J))
            good = good and lhs == rhs and lhs < Fr(1, p ** m)
report("(c) (p-1) sum_{j=1..J} p^-(m+j) = p^-m (1 - p^-J) < p^-m", good)

# ---------------------------------------------------------------- (d)
for p in (2, 3, 5, 7):
    Phi = sp.Poly(sum(g ** j for j in range(p)), g)
    inv = sp.Poly(sum(sp.Rational(j, p) * g ** j for j in range(p)), g)
    prod = sp.Poly(g - 1, g) * inv
    report("(d) (g-1) (1/p) sum j g^j = 1 mod Phi_p, p = %d" % p,
           (sp.rem(prod, Phi) - sp.Poly(1, g)).is_zero)
good = True
for p in (2, 3, 5):
    for l in range(0, 4):
        n = p ** l
        good = good and sp.expand((g - 1) * sum(g ** j for j in range(n)) - (g ** n - 1)) == 0
report("(d) g^(p^l) - 1 = (g-1)(1 + ... + g^(p^l - 1))", good)

# ---------------------------------------------------------------- (e)
good = True
for n in range(1, 13):
    e = sp.Poly(sp.expand((c * Y + d) ** n - Y ** n), Y)
    top = e.coeff_monomial(Y ** n)
    good = good and sp.expand(top - (c ** n - 1)) == 0
    good = good and sp.rem(sp.Poly(c ** n - 1, c), sp.Poly(c - 1, c)).is_zero
    for k in range(n):
        ck = e.coeff_monomial(Y ** k)
        good = good and sp.expand(ck - comb(n, k) * c ** k * d ** (n - k)) == 0  # a multiple of d
report("(e) coefficients of (cY+d)^n - Y^n, n <= 12", good)
good = True
yy = sp.Integer(0)
for n in range(1, 11):
    yy = sp.expand(c * yy + (c - 1) / rho)
    good = good and sp.simplify(yy - (c ** n - 1) / rho) == 0
report("(e) the iterates of 0 under Y -> cY + (c-1)/rho are (c^n - 1)/rho, n <= 10", good)

# ---------------------------------------------------------------- (f)


def vp(q, p):
    """p-adic valuation of a non-zero rational."""
    q = Fr(q)
    n, dd, v = q.numerator, q.denominator, 0
    while n % p == 0:
        n //= p
        v += 1
    while dd % p == 0:
        dd //= p
        v -= 1
    return v


class K:
    """Q[rho]/(rho^k - p) with the exact valuation v(rho) = 1/k."""

    def __init__(self, p, k):
        self.p, self.k = p, k

    def zero(self):
        return [Fr(0)] * self.k

    def one(self):
        return [Fr(1)] + [Fr(0)] * (self.k - 1)

    def mul(self, a, b):
        k, p = self.k, self.p
        out = [Fr(0)] * k
        for i, ai in enumerate(a):
            if ai == 0:
                continue
            for j, bj in enumerate(b):
                if bj == 0:
                    continue
                e = i + j
                if e >= k:
                    out[e - k] += ai * bj * p
                else:
                    out[e] += ai * bj
        return out

    def add(self, a, b):
        return [u + w for u, w in zip(a, b)]

    def scal(self, q, a):
        return [Fr(q) * u for u in a]

    def rho_pow(self, e):
        """rho^e for any integer e (rho^-1 = rho^(k-1)/p)."""
        k, p = self.k, self.p
        q, r = divmod(e, k)  # rho^e = p^q rho^r
        out = [Fr(0)] * k
        out[r] = Fr(p) ** q
        return out

    def val(self, a):
        vs = [vp(u, self.p) + Fr(j, self.k) for j, u in enumerate(a) if u != 0]
        return min(vs) if vs else None

    def rand(self):
        p = self.p
        return [Fr(random.randint(-9, 9)) * Fr(p) ** random.randint(-2, 2) for _ in range(self.k)]


def pmul(F, A, B):
    out = [F.zero() for _ in range(len(A) + len(B) - 1)]
    for i, a in enumerate(A):
        for j, b in enumerate(B):
            out[i + j] = F.add(out[i + j], F.mul(a, b))
    return out


def padd(F, A, B):
    n = max(len(A), len(B))
    A = A + [F.zero()] * (n - len(A))
    B = B + [F.zero()] * (n - len(B))
    return [F.add(a, b) for a, b in zip(A, B)]


def gauss(F, A):
    vs = [F.val(a) for a in A if F.val(a) is not None]
    return min(vs) if vs else None


def run_f(p, k, trials):
    F = K(p, k)
    # P(X) = X^p + sum_{0<i<p} C(p,i) rho^(i-p) X^i
    P = [F.zero()] + [F.scal(comb(p, i), F.rho_pow(i - p)) for i in range(1, p)] + [F.one()]
    Ppow = [[F.one()]]
    for _ in range(4):
        Ppow.append(pmul(F, Ppow[-1], P))
    eq = 0
    tr_ok = 0
    for _ in range(trials):
        a = [[F.rand() for _ in range(random.randint(1, 4))] for _ in range(p)]
        f = [F.zero()]
        for i in range(p):
            # a_i(P(X)) X^i
            t = [F.zero()]
            for e, coef in enumerate(a[i]):
                t = padd(F, t, pmul(F, [coef], Ppow[e]))
            f = padd(F, f, [F.zero()] * i + t)
        vf = gauss(F, f)
        va = min(gauss(F, ai) for ai in a if gauss(F, ai) is not None) if any(gauss(F, ai) is not None for ai in a) else None
        if vf == va:
            eq += 1
        # trace: sum_i a_i(Z) (-1)^i rho^(-i)
        Rf = [F.zero()]
        for i in range(p):
            Rf = padd(F, Rf, pmul(F, [F.scal((-1) ** i, F.rho_pow(-i))], a[i]))
        vR = gauss(F, Rf)
        if vf is None or vR is None or vR >= vf - Fr(p - 1, k):
            tr_ok += 1
    return eq, tr_ok


for (p, k) in [(2, 2), (2, 3), (3, 3), (3, 4), (5, 5), (5, 7)]:
    trials = 200 if p < 5 else 60
    eq, tr_ok = run_f(p, k, trials)
    report("(f) orthonormal basis, p = %d, v(rho) = 1/%d" % (p, k), eq == trials, "%d of %d" % (eq, trials))
    report("(f) trace bound v(Rf) >= v(f) - (p-1) v(rho), p = %d, v(rho) = 1/%d" % (p, k), tr_ok == trials,
           "%d of %d" % (tr_ok, trials))
# control: v(rho) = 1 > 1/(p-1) for p = 3: f = Z = P(X) has a_0 = Z of Gauss valuation 0
F = K(3, 1)
P = [F.zero()] + [F.scal(comb(3, i), F.rho_pow(i - 3)) for i in range(1, 3)] + [F.one()]
report("(f) control: for p = 3 and v(rho) = 1 the Gauss valuation of P(X) is negative",
       gauss(F, P) is not None and gauss(F, P) < 0, "v = %s" % gauss(F, P))

print("ALL PASS" if OK else "SOME CHECK FAILED")
