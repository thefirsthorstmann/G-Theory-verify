"""Third version (27 December 2026): R_l by discrete logarithms when l divides g and a > 1 is\nfound by lifting the solutions modulo l^k to l^(k+1), in place of testing every vector.\n\nShared routines (27 December 2026): the relations among the elements
gamma_t = z^t + z^(-t) of A_p = F_2[z]/(Phi_p(z)), by the ideal of relations and its
decomposition over the Galois rings of (Z/l^a)[x]/(x^g - 2).

Written independently of the other programs; it imports none of them.

Conventions.
  - Elements of F_2[z]/(z^p - 1) are Python integers (bit i is the coefficient of z^i).
    F_2[z]/(z^p - 1) = F_2 x A_p, and every product of the gamma_t lies in 0 x A_p, whose
    unit element is E = z + z^2 + ... + z^(p-1) (the image of 1 + Phi_p).  So a product of
    gamma_t equals 1 in A_p exactly when it equals E here.
  - Classes: residues prime to p modulo sign, written as t in 1..(p-1)/2.
  - f: least f >= 1 with 2^f = +-1 mod p; g = (p-1)/(2f); M = 2^f - 1.
  - w: a generator of the classes with w^g = 2 (as classes).  Every class is 2^i w^j for exactly
    one 0 <= i < f, 0 <= j < g.
  - A set S of classes is the vector V = (V_0, ..., V_(g-1)), 0 <= V_j <= M, whose binary digit i
    of V_j is 1 exactly when 2^i w^j lies in S.  Then prod_(t in S) gamma_t = psi(V) with
    psi(V) = prod_j gamma_(w^j)^(V_j).
  - x acts on vectors by (xV)_j = V_(j-1) for j >= 1 and (xV)_0 = 2 V_(g-1); psi(xV) is the
    image of psi(V) under z -> z^w.  So R = ker psi is an ideal of (Z/M)[x]/(x^g - 2).
"""
from itertools import product as iproduct
from math import comb

from sympy import factorint, cyclotomic_poly, divisors, Poly, symbols, GF
from sympy import factor_list

X = symbols("x")


# ---------------------------------------------------------------- arithmetic in F_2[z]/(z^p-1)

class Ring:
    def __init__(self, p):
        self.p = p
        self.mask = (1 << p) - 1
        self.E = self.mask ^ 1          # z + ... + z^(p-1), the unit of 0 x A_p

    def rot(self, a, i):
        p = self.p
        i %= p
        if i == 0:
            return a
        return ((a << i) | (a >> (p - i))) & self.mask

    def mul(self, a, b):
        if bin(a).count("1") < bin(b).count("1"):
            a, b = b, a
        r = 0
        i = 0
        while b:
            if b & 1:
                r ^= self.rot(a, i)
            b >>= 1
            i += 1
        return r

    def sq(self, a):
        p = self.p
        r = 0
        i = 0
        while a:
            if a & 1:
                r ^= 1 << ((2 * i) % p)
            a >>= 1
            i += 1
        return r

    def pow(self, a, n):
        """a^n inside 0 x A_p; n >= 0; a^0 = E."""
        r = self.E
        for bit in bin(n)[2:] if n > 0 else "":
            r = self.sq(r)
            if bit == "1":
                r = self.mul(r, a)
        return r

    def gamma(self, t):
        p = self.p
        t %= p
        return (1 << t) | (1 << ((p - t) % p))

    def product_of_gammas(self, classes):
        r = self.E
        for t in classes:
            r = self.mul(r, self.gamma(t))
        return r


# ---------------------------------------------------------------- classes, f, g, w

def cls(t, p):
    t %= p
    return min(t, p - t)


def order_f(p):
    f, v = 1, 2 % p
    while v not in (1, p - 1):
        v = (v * 2) % p
        f += 1
    return f


def class_generator(p, g):
    """A generator w of (Z/p)^*/{+-1} with w^g = 2 as classes."""
    n = (p - 1) // 2
    for w in range(2, p):
        if cls(pow(w, g, p), p) != cls(2, p):
            continue
        # order of w in the classes
        seen, v, k = set(), 1, 0
        v = w % p
        k = 1
        while cls(v, p) != 1:
            v = (v * w) % p
            k += 1
        if k == n:
            return w
    raise ValueError("no generator")


def coordinates(p):
    """f, g, w and the map class -> (i, j) with class = 2^i w^j."""
    f = order_f(p)
    n = (p - 1) // 2
    g = n // f
    w = class_generator(p, g) if p > 3 else 1
    where = {}
    for j in range(g):
        for i in range(f):
            where[cls(pow(2, i, p) * pow(w, j, p), p)] = (i, j)
    assert len(where) == n
    return f, g, w, where


def set_to_vector(S, f, g, where):
    V = [0] * g
    for t in S:
        i, j = where[t]
        V[j] |= 1 << i
    return V


def vector_to_set(V, f, g, w, p):
    S = []
    for j in range(g):
        for i in range(f):
            if (V[j] >> i) & 1:
                S.append(cls(pow(2, i, p) * pow(w, j, p), p))
    return sorted(S)


def psi(ring, V, g, w):
    p = ring.p
    r = ring.E
    for j in range(g):
        if V[j]:
            r = ring.mul(r, ring.pow(ring.gamma(pow(w, j, p)), V[j]))
    return r


# ---------------------------------------------------------------- factoring M = 2^f - 1

def factor_M(f):
    fac = {}
    for d in divisors(f):
        v = int(cyclotomic_poly(d, 2))
        if v == 1:
            continue
        for q, e in factorint(v).items():
            fac[int(q)] = fac.get(int(q), 0) + int(e)
    chk = 1
    for q, e in fac.items():
        chk *= q ** e
    assert chk == (1 << f) - 1
    return fac


# ---------------------------------------------------------------- (Z/m)[x]/(x^g - 2)

def pmulmod(A, B, g, m):
    """Product in (Z/m)[x]/(x^g - 2); A, B coefficient lists of length g."""
    C = [0] * (2 * g)
    for i, a in enumerate(A):
        if a:
            for j, b in enumerate(B):
                if b:
                    C[i + j] += a * b
    for k in range(2 * g - 1, g - 1, -1):
        if C[k]:
            C[k - g] += 2 * C[k]
            C[k] = 0
    return [c % m for c in C[:g]]


def xshift(V, g, m):
    """x V in (Z/m)[x]/(x^g - 2)."""
    return [(2 * V[g - 1]) % m] + [V[j] % m for j in range(g - 1)]


def idempotents_mod_prime_power(g, l, a):
    """Primitive idempotents of (Z/l^a)[x]/(x^g - 2) when l is odd and l does not divide g,
    as (coefficient list, degree of the factor).  Returns None when x^g - 2 is not squarefree
    mod l."""
    m = l ** a
    if g == 1:
        return [([1], 1)]
    if g % l == 0:
        return None
    F = Poly(X ** g - 2, X, modulus=l)
    _, facs = F.factor_list()
    out = []
    for phi, mult in facs:
        assert mult == 1
        Ei = F.quo(phi)
        s, t, h = Ei.gcdex(phi)          # s*Ei + t*phi = h = 1
        assert h.degree() == 0
        e = (s * Ei).rem(F)
        coeffs = [int(c) % l for c in reversed(e.all_coeffs())]
        coeffs += [0] * (g - len(coeffs))
        # lift the idempotent from l to l^a: e <- 3e^2 - 2e^3
        cur = coeffs
        for _ in range(a + 2):
            e2 = pmulmod(cur, cur, g, m)
            e3 = pmulmod(e2, cur, g, m)
            cur = [(3 * u - 2 * v) % m for u, v in zip(e2, e3)]
        assert pmulmod(cur, cur, g, m) == cur
        out.append((cur, phi.degree()))
    # they sum to 1 and are orthogonal
    tot = [0] * g
    for e, _ in out:
        tot = [(u + v) % m for u, v in zip(tot, e)]
    assert tot == [1] + [0] * (g - 1)
    for (e1, _), (e2, _) in iproduct(out, out):
        if e1 is not e2:
            assert pmulmod(e1, e2, g, m) == [0] * g
    return out


def element_order_l_power(ring, u, l, amax):
    """Least v with u^(l^v) = E (u has order dividing l^amax)."""
    v = 0
    while u != ring.E:
        u = ring.pow(u, l)
        v += 1
        assert v <= amax
    return v


def group_closure(gens, g, m):
    """All Z-combinations of the vectors gens modulo m (as tuples)."""
    elems = {tuple([0] * g)}
    for gen in gens:
        gen = tuple(x % m for x in gen)
        new = set(elems)
        frontier = list(elems)
        while frontier:
            nxt = []
            for v in frontier:
                s = tuple((a + b) % m for a, b in zip(v, gen))
                if s not in new:
                    new.add(s)
                    nxt.append(s)
            frontier = nxt
        elems = new
    return elems


def relation_part(ring, f, g, w, l, a, brute_limit=3_000_000):
    """R_l = {V in (Z/l^a)^g : psi((M/l^a) V) = 1}, as a set of tuples, and the method used."""
    M = (1 << f) - 1
    m = l ** a
    cof = M // m
    base = [ring.pow(ring.gamma(pow(w, j, ring.p)), cof) for j in range(g)]

    def psi_l(V):
        r = ring.E
        for j in range(g):
            if V[j] % m:
                r = ring.mul(r, ring.pow(base[j], V[j] % m))
        return r

    ids = idempotents_mod_prime_power(g, l, a)
    if ids is None:
        el, how = relation_part_by_logs(ring.p, f, g, w, l, a)
        if el is not None:
            for V in list(el)[:2000]:
                assert psi_l(V) == ring.E
            return el, how
    if ids is not None:
        gens = []
        for e, d in ids:
            # generators of C_i: e x^k, k < g (more than needed, all in C_i)
            vecs = []
            cur = list(e)
            for k in range(g):
                vecs.append(cur)
                cur = xshift(cur, g, m)
            b = 0
            for vec in vecs:
                b = max(b, element_order_l_power(ring, psi_l(vec), l, a))
            # R_l meets C_i in l^b C_i (C_i is a Galois ring, its ideals are l^b C_i)
            if b < a:
                gens += [[(l ** b) * c % m for c in vec] for vec in vecs]
            ids_size = None
        size_expected = 1
        for e, d in ids:
            pass
        elems = group_closure(gens, g, m) if gens else {tuple([0] * g)}
        # every element found is a relation
        for V in list(elems)[:2000]:
            assert psi_l(V) == ring.E
        return elems, "idempotents"
    # l divides g: test every vector
    if m ** g > brute_limit:
        return None, "undecided (l divides g and (l^a)^g is large)"
    elems = set()
    for V in iproduct(range(m), repeat=g):
        if psi_l(V) == ring.E:
            elems.add(tuple(V))
    return elems, "every vector"


def relation_ideal(p, enum_limit=5_000_000):
    """The ideal R of relations at p, enumerated, with f, g, w, where, the factorisation."""
    ring = Ring(p)
    f, g, w, where = coordinates(p)
    M = (1 << f) - 1
    if M == 1:
        return dict(ring=ring, f=f, g=g, w=w, where=where, fac={}, parts={}, R=[tuple([0] * g)],
                    size=1, method={})
    fac = factor_M(f)
    parts, method = {}, {}
    size = 1
    for l, a in sorted(fac.items()):
        el, how = relation_part(ring, f, g, w, l, a)
        method[l] = how
        if el is None:
            return dict(ring=ring, f=f, g=g, w=w, where=where, fac=fac, parts=parts, R=None,
                        size=None, method=method)
        parts[l] = el
        size *= len(el)
    if size > enum_limit:
        return dict(ring=ring, f=f, g=g, w=w, where=where, fac=fac, parts=parts, R=None,
                    size=size, method=method)
    # CRT: V = sum_l (M/l^a) u_l V_l, u_l (M/l^a) = 1 mod l^a
    R = [tuple([0] * g)]
    for l, a in sorted(fac.items()):
        m = l ** a
        c = (M // m) * pow(M // m, -1, m) % M
        nonzero = [V for V in parts[l]]
        R = [tuple((x + c * y) % M for x, y in zip(U, V)) for U in R for V in nonzero]
    return dict(ring=ring, f=f, g=g, w=w, where=where, fac=fac, parts=parts, R=R, size=size,
                method=method)


def popcount_vec(V):
    return sum(bin(v).count("1") for v in V)


def shortest(info):
    """l(p), the list of shortest relations as vectors (0 <= V_j <= M), and counts."""
    f, g = info["f"], info["g"]
    M = (1 << f) - 1
    R = info["R"]
    best = None
    for V in R:
        if any(V):
            c = popcount_vec(V)
            if best is None or c < best:
                best = c
    orbits = []
    for j in range(g):
        V = [0] * g
        V[j] = M
        orbits.append(tuple(V))
    if M == 1:
        return f, orbits
    if best is None or best > f:
        return f, orbits
    short = [V for V in R if any(V) and popcount_vec(V) == best]
    if best == f:
        short = orbits + short
    return best, short


def stabiliser_e(S, p):
    """Least e >= 1 with 2^e S = S as sets of classes."""
    Sset = set(S)
    e = 1
    while True:
        if {cls(pow(2, e, p) * t, p) for t in Sset} == Sset:
            return e
        e += 1


def kind(S, p, f):
    e = stabiliser_e(S, p)
    t0 = S[0]
    orbit = sorted({cls(pow(2, e * k, p) * t0, p) for k in range(f)})
    single = orbit == sorted(S)
    if single and e == 1:
        return e, "orbit of doubling"
    if e == f:
        return e, "kept by no power 2^e with e < f"
    if single and e == 1:
        return e, "orbit of doubling"
    if single and e == 2:
        return e, "half orbit (orbit of t -> 4t)"
    if single:
        return e, "orbit of t -> 2^%d t (a norm to the field of 2^%d elements)" % (e, e)
    return e, "union of %d orbits of t -> 2^%d t" % (len(S) * e // f, e)


def chance_expectation(n, length, size_R, f, g):
    """Number of sets of `length` classes expected to have product 1 if products were spread
    uniformly over the image of psi: C(n, length) * |R| / M^g (exact fraction)."""
    from fractions import Fraction
    M = (1 << f) - 1
    return Fraction(comb(n, length) * size_R, M ** g)


# ---------------------------------------------------------------- second method: discrete logarithms
# (added in the second version, 27 December 2026)
#
# A_p^+ = F_2[gamma_1] is F_2[y]/(psibar_p(y)), psibar_p of degree n = (p-1)/2 with g irreducible
# factors of degree f.  Let P be one factor and K = F_2[y]/P; its root y is delta_1, and
# delta_s = zeta^s + zeta^(-s) (zeta a root of unity of order p over K) satisfies
# delta_0 = 0, delta_1 = y, delta_(s+1) = y delta_s + delta_(s-1).  The g components of A_p^+
# send gamma_t to delta_(c t), c = w^k (k < g).  So psi(V) = 1 exactly when
# sum_j V_j L(w^(j+k)) = 0 mod M for every k, L the discrete logarithm in K^*.  Modulo l^a only
# the logarithms of the (M/l^a)-th powers in the cyclic group mu_(l^a) are needed.

def _gf2_mul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def _gf2_mod(a, P):
    dP = P.bit_length() - 1
    while a.bit_length() - 1 >= dP:
        a ^= P << (a.bit_length() - 1 - dP)
    return a


def minimal_polynomial_of_gamma1(p):
    """psibar_p as an integer bit mask (bit i = coefficient of y^i), from the powers of gamma_1 in
    F_2[z]/(z^p - 1) by elimination over F_2."""
    ring = Ring(p)
    n = (p - 1) // 2
    # powers 1 (= E), gamma, ..., gamma^n
    pw = [ring.E]
    for _ in range(n):
        pw.append(ring.mul(pw[-1], ring.gamma(1)))
    # find the dependence: rows = powers, track combination
    basis = {}   # pivot bit -> (vector, combination)
    for i, v in enumerate(pw):
        comb_ = 1 << i
        while v:
            top = v.bit_length() - 1
            if top in basis:
                bv, bc = basis[top]
                v ^= bv
                comb_ ^= bc
            else:
                basis[top] = (v, comb_)
                break
        if v == 0:
            return comb_     # the relation among 1, gamma, ..., gamma^i
    raise ValueError("no relation")


def _irreducible_factor(Pmask, f):
    coeffs = [(Pmask >> i) & 1 for i in range(Pmask.bit_length())]
    F = Poly(list(reversed(coeffs)), X, modulus=2)
    _, facs = F.factor_list()
    for phi, mult in facs:
        assert phi.degree() == f and mult == 1
    phi = facs[0][0]
    m = 0
    for i, c in enumerate(reversed(phi.all_coeffs())):
        if int(c) % 2:
            m |= 1 << i
    return m


def relation_part_by_logs(p, f, g, w, l, a, limit=3_000_000):
    """R_l by discrete logarithms in mu_(l^a) of one component field; kernel by elimination mod l
    when a = 1, by testing every vector when a > 1 and (l^a)^g <= limit."""
    M = (1 << f) - 1
    m = l ** a
    n = (p - 1) // 2
    psibar = minimal_polynomial_of_gamma1(p)
    assert psibar.bit_length() - 1 == n
    P = _irreducible_factor(psibar, f)

    def kmul(x, y):
        return _gf2_mod(_gf2_mul(x, y), P)

    def kpow(x, e):
        r = 1
        while e:
            if e & 1:
                r = kmul(r, x)
            x = kmul(x, x)
            e >>= 1
        return r

    y = 2  # the class of y
    delta = [0, y]
    for s in range(1, p):
        delta.append(_gf2_mod(_gf2_mul(y, delta[s]), P) ^ delta[s - 1])
    # generator of mu_m
    h = None
    for cand in range(2, 1 << min(f, 20)):
        hc = kpow(cand, M // m)
        if kpow(hc, m // l) != 1:
            h = hc
            break
    assert h is not None and kpow(h, m) == 1
    table = {}
    cur = 1
    for k in range(m):
        table[cur] = k
        cur = kmul(cur, h)
    assert cur == 1 and len(table) == m

    def L(s):
        return table[kpow(delta[s % p], M // m)]

    Om = [[L(pow(w, j + k, p)) for j in range(g)] for k in range(g)]
    if a == 1:
        # kernel mod l by elimination
        rows = [r[:] for r in Om]
        piv_cols = []
        r_i = 0
        for c in range(g):
            pr = next((i for i in range(r_i, g) if rows[i][c] % l), None)
            if pr is None:
                continue
            rows[r_i], rows[pr] = rows[pr], rows[r_i]
            inv = pow(rows[r_i][c], -1, l)
            rows[r_i] = [(x * inv) % l for x in rows[r_i]]
            for i in range(g):
                if i != r_i and rows[i][c] % l:
                    fct = rows[i][c]
                    rows[i] = [(x - fct * yv) % l for x, yv in zip(rows[i], rows[r_i])]
            piv_cols.append(c)
            r_i += 1
        free = [c for c in range(g) if c not in piv_cols]
        gens = []
        for fc in free:
            v = [0] * g
            v[fc] = 1
            for i, pc in enumerate(piv_cols):
                v[pc] = (-rows[i][fc]) % l
            gens.append(v)
        el = group_closure(gens, g, m) if gens else {tuple([0] * g)}
        for V in el:
            assert all(sum(Om[k][j] * V[j] for j in range(g)) % m == 0 for k in range(g))
        return el, "discrete logarithms, elimination mod l"
    # a > 1 (third version): lift the solutions from l^k to l^(k+1).  Every solution modulo
    # l^(k+1) reduces to a solution modulo l^k, so it is V0 + l^k t with V0 a solution modulo l^k
    # (entries in [0, l^k)) and t in F_l^g solving Om t = -(Om V0)/l^k modulo l.
    def solve_mod_l(rhs):
        # all t in F_l^g with Om t = rhs (mod l)
        rows = [[x % l for x in Om[k]] + [rhs[k] % l] for k in range(g)]
        piv = []
        r_i = 0
        for c in range(g):
            pr = next((i for i in range(r_i, g) if rows[i][c]), None)
            if pr is None:
                continue
            rows[r_i], rows[pr] = rows[pr], rows[r_i]
            inv = pow(rows[r_i][c], -1, l)
            rows[r_i] = [(x * inv) % l for x in rows[r_i]]
            for i in range(g):
                if i != r_i and rows[i][c]:
                    fct = rows[i][c]
                    rows[i] = [(x - fct * yv) % l for x, yv in zip(rows[i], rows[r_i])]
            piv.append(c)
            r_i += 1
        if any(rows[i][g] for i in range(r_i, g)):
            return []
        free = [c for c in range(g) if c not in piv]
        sols = []
        for vals in iproduct(range(l), repeat=len(free)):
            t = [0] * g
            for c, v in zip(free, vals):
                t[c] = v
            for i, pc in enumerate(piv):
                t[pc] = (rows[i][g] - sum(rows[i][c] * t[c] for c in free)) % l
            sols.append(t)
        return sols

    S = [[0] * g]
    for k in range(a):
        lk = l ** k
        new = []
        for V0 in S:
            AV = [sum(Om[r][j] * V0[j] for j in range(g)) for r in range(g)]
            assert all(x % lk == 0 for x in AV)
            rhs = [(-(x // lk)) % l for x in AV]
            for t in solve_mod_l(rhs):
                new.append([V0[j] + lk * t[j] for j in range(g)])
            if len(new) > limit:
                return None, "undecided (R_l too large to list)"
        S = new
    el = {tuple(v % m for v in V) for V in S}
    for V in el:
        assert all(sum(Om[k][j] * V[j] for j in range(g)) % m == 0 for k in range(g))
    return el, "discrete logarithms, lifting from l to l^a"
