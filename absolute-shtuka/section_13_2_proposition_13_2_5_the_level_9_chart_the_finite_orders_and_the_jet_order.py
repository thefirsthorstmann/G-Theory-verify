"""
section_13_2_proposition_13_2_5_the_level_9_chart_the_finite_orders_and_the_jet_order.py (24 December 2026): the
level-9 chart, the finite-order neighbourhoods at its worst point, and the jet order through which the positive loop
group acts on each bound, with the question whether the general local model statement asks for a completed limit
(Proposition 13.2.5).

Correction (24 December 2026): a first version of this program tested the stability condition with tr X = -2 as the
identity X^2 + 2X + 2 = (det X - 2) I, which has the wrong sign: Cayley-Hamilton gives X^2 + 2X + 2 = (2 - det X) I
when tr X = -2. The condition it expresses, det X = 2, is unchanged, and so is every other check; this version
corrects that one check.

Builds on: version 7, Propositions 9.12, 9.13 and 9.14;
Fargues and Scholze, arXiv:2102.13459v4, Proposition VI.2.8 (p. 201);
Pappas and Rapoport, arXiv:2106.08270v6, the construction (4.9.3) (p. 100).

Pinned, all exact:
- F1. The naive local model of GL_2 restricted from Z_2[i] to Z_2, with
  mu' = ((1,0),(1,0)), in the chart F = {X w + pi w} at the worst point
  F_0 = pi (Lambda tensor k): stability under pi is X^2 + 2X + 2 = 0; the
  Kottwitz condition is tr X = -2 and det X = 2, the same on F and on the
  quotient; under the Kottwitz condition stability holds identically
  (Cayley-Hamilton); eliminating d = -2 - a gives a^2 + 2a + 2 + bc = 0, the
  hypersurface of version 7, Proposition 9.13. Its content is 1; modulo 2 it is
  a^2 + bc, whose singular locus is the origin alone, so the projective conic
  is smooth and the cone irreducible; over Q the hypersurface is smooth.
- F2. At the worst point the complete local ring R' = Z_2[[a,b,c]]/(f) is
  regular of dimension 3: f is 2 modulo m^2 for m = (2,a,b,c), and in R' one
  has 2(1 + a) = -(a^2 + bc), so 2 lies in m'^2.
- F3. Finite orders. For n = 0..4 the ring R'/m'^(n+1) has order
  2^binomial(n+3,3); so has Z_2[[s,t]]/(2,s,t)^(n+1), the ring at a point where
  the local model is smooth over Z_2; their additive groups differ for every
  n >= 1 (at n = 1: (Z/2)^4 against Z/4 + (Z/2)^2). So each finite-order
  statement is a non-trivial constraint.
- F4. Jet order. On Gr_{<=(a,0)}, the lattices xi^a L0 in L in L0 of colength a,
  over O = Z/2^N (xi = 2, the special fibre's Witt vectors of F_2) and over
  O = F_2[t]/t^N (xi = t), for a = 1, 2, 4: the number of lattices is
  1 + 2 + ... + 2^a; every g = 1 + xi^a Y fixes every lattice; g = 1 + xi^(a-1) E_12
  moves at least one. So the loop group acts through jets of order exactly a:
  1 for the minuscule bound (1,0), 2 for one coroot (1,-1) ~ (2,0), 4 for twice
  the coroot (2,-2) ~ (4,0). This equals the m of Fargues-Scholze VI.2.8, the
  largest weight of the bound on Lie GL_2.

READING, open (may or may not be physics in terms of our current understanding):
the bound sees finitely many orders; the completed object enters elsewhere,
through the deformations of the shtuka (subsection 13.2).
"""
import itertools
from math import comb
import sympy as sp

FAIL = []


def check(name, cond):
    print(("HOLDS  " if cond else "FAILS  ") + name)
    if not cond:
        FAIL.append(name)


# ---------------------------------------------------------------- F1
print("F1. The level-9 chart at the worst point")
a, b, c, d, T = sp.symbols('a b c d T')
pi_ = 1 + sp.I
check("pi = 1 + i satisfies pi^2 - 2 pi + 2 = 0", sp.expand(pi_**2 - 2*pi_ + 2) == 0)
X = sp.Matrix([[a, b], [c, d]])
I2 = sp.eye(2)
# Lambda tensor R = R^2 + pi R^2, element u + pi w; pi (u + pi w) = -2 w + pi (u + 2 w).
# F = {X w + pi w}: the image of X w + pi w is u' = -2 w, w' = (X + 2) w; it lies in F iff
# X (X + 2) w = -2 w for all w.
stab = sp.expand(X * (X + 2*I2) + 2*I2)
check("stability of F under pi is X^2 + 2X + 2 = 0",
      stab == sp.expand(X**2 + 2*X + 2*I2))
# pi acts on F, in the coordinate w, by X + 2.
cp_F = sp.expand((X + 2*I2).charpoly(T).as_expr())
target = T**2 - 2*T + 2
# The 4x4 matrix of pi on Lambda tensor R in the basis (e1, e2, pi e1, pi e2):
Pi = sp.zeros(4, 4)
# pi e_j = pi e_j ; pi (pi e_j) = -2 e_j + 2 pi e_j
Pi[2, 0] = 1; Pi[3, 1] = 1
Pi[0, 2] = -2; Pi[2, 2] = 2; Pi[1, 3] = -2; Pi[3, 3] = 2
cp_total = sp.factor(Pi.charpoly(T).as_expr())
check("pi on Lambda tensor R has characteristic polynomial (T^2 - 2T + 2)^2",
      sp.expand(cp_total - target**2) == 0)
check("pi acts on F, in the coordinate w, with characteristic polynomial T^2 - tr(X+2) T + det(X+2)",
      sp.expand(cp_F - (T**2 - (X + 2*I2).trace()*T + (X + 2*I2).det())) == 0)
# Kottwitz on F: tr(X + 2) = 2, det(X + 2) = 2  <=>  tr X = -2, det X = 2
check("the Kottwitz condition on F is tr X = -2 and det X = 2",
      sp.simplify(sp.expand((X + 2*I2).trace() - 2) - (X.trace() + 2)) == 0 and
      sp.expand((X + 2*I2).det() - 2 - (X.det() - 2) - 2*(X.trace() + 2)) == 0)
q_quot = sp.div(sp.expand(target**2), target, T)
check("the quotient then has the same characteristic polynomial (multiplicativity)",
      sp.expand(q_quot[0] - target) == 0 and q_quot[1] == 0)
# Cayley-Hamilton: X^2 - tr(X) X + det(X) = 0; with tr = -2 and det = 2 it is X^2 + 2X + 2 = 0
sub = {d: -2 - a}
detX = sp.expand(X.det().subs(sub))
ch = sp.expand((X**2 - X.trace()*X + X.det()*I2).subs(sub))
check("Cayley-Hamilton holds identically for X with d = -2 - a", ch == sp.zeros(2, 2))
stab_sub = sp.expand(stab.subs(sub))
# stab_sub = (det X - 2) * I2 when tr X = -2
check("with tr X = -2, stability reads (2 - det X) I = 0, that is det X = 2",
      sp.expand(stab_sub - (2 - detX)*I2) == sp.zeros(2, 2))
f = sp.expand(-(detX - 2))
check("eliminating d gives f = a^2 + 2a + 2 + bc (version 7, Prop 9.13)",
      sp.expand(f - (a**2 + 2*a + 2 + b*c)) == 0)
check("content of f is 1 (coefficient of a^2 is 1), so the chart is flat over Z_2",
      sp.Poly(f, a, b, c).coeff_monomial(a**2) == 1)
fbar = sp.Poly(f, a, b, c, modulus=2)
check("f modulo 2 is a^2 + bc", fbar == sp.Poly(a**2 + b*c, a, b, c, modulus=2))
G = sp.groebner([a**2 + b*c, sp.diff(a**2 + b*c, a), sp.diff(a**2 + b*c, b),
                 sp.diff(a**2 + b*c, c)], a, b, c, modulus=2, order='lex')
check("modulo 2 the singular locus is the origin alone (radical of the Jacobian ideal)",
      set(G.exprs) == {a**2, b, c})
Gq = sp.groebner([f, sp.diff(f, a), sp.diff(f, b), sp.diff(f, c)], a, b, c, order='lex')
check("over Q the hypersurface f = 0 is smooth (Jacobian ideal is the unit ideal)",
      list(Gq.exprs) == [1])
check("the special point (a,b,c) = (0,0,0) lies on the special fibre", fbar.eval({a: 0, b: 0, c: 0}) == 0)

# ---------------------------------------------------------------- F2
print("\nF2. Regularity at the worst point")
check("f = 2 + (2a + a^2 + bc), the bracket in m^2 for m = (2,a,b,c)",
      sp.expand(f - 2 - (2*a + a**2 + b*c)) == 0)
check("2(1 + a) = f - (a^2 + bc), so 2 lies in m'^2 in R' (1 + a a unit)",
      sp.expand(2*(1 + a) - (f - (a**2 + b*c))) == 0)


# ---------------------------------------------------------------- F3
def monomials(k, deg):
    out = []
    for tot in range(deg + 1):
        for e in itertools.product(range(tot + 1), repeat=k):
            if sum(e) == tot:
                out.append(e)
    return out


def diagonal_factors(rows, ncols):
    """Diagonalize an integer matrix by unimodular row and column operations;
    return the nonzero diagonal entries (absolute values) and the rank."""
    M = [r[:] for r in rows]
    nr = len(M)
    diag = []
    r0 = 0
    for col0 in range(ncols):
        # find pivot of minimal absolute value in the submatrix M[r0:][col0:]
        while True:
            piv = None
            for i in range(r0, nr):
                for j in range(col0, ncols):
                    if M[i][j] != 0 and (piv is None or abs(M[i][j]) < abs(M[piv[0]][piv[1]])):
                        piv = (i, j)
            if piv is None:
                return diag, len(diag)
            i, j = piv
            M[r0], M[i] = M[i], M[r0]
            for row in M:
                row[col0], row[j] = row[j], row[col0]
            p = M[r0][col0]
            done = True
            for i in range(r0 + 1, nr):
                if M[i][col0]:
                    qq = M[i][col0] // p
                    if qq:
                        M[i] = [x - qq*y for x, y in zip(M[i], M[r0])]
                    if M[i][col0]:
                        done = False
            for j in range(col0 + 1, ncols):
                if M[r0][j]:
                    qq = M[r0][j] // p
                    if qq:
                        for row in M:
                            row[j] -= qq*row[col0]
                    if M[r0][j]:
                        done = False
            if done:
                diag.append(abs(p))
                r0 += 1
                break
    return diag, len(diag)


def group_of_truncation(nvars, rel_polys, n):
    """Additive group of Z[x]/(rels + m^(n+1)), m = (2, x_1..x_k): returns the sorted list
    of exponents e with cyclic factors Z/2^e (and asserts the group is a finite 2-group)."""
    xs = sp.symbols('x0:%d' % nvars)
    gens = monomials(nvars, n)
    index = {e: i for i, e in enumerate(gens)}
    rows = []
    for e in gens:  # torsion: 2^(n+1-|e|) x^e lies in m^(n+1)
        r = [0]*len(gens)
        r[index[e]] = 2**(n + 1 - sum(e))
        rows.append(r)
    for rel in rel_polys:
        for be in gens:
            mono = sp.Integer(1)
            for v, k in zip(xs, be):
                mono *= v**k
            P = sp.Poly(sp.expand(rel(*xs)*mono), *xs)
            r = [0]*len(gens)
            for mon, coef in P.terms():
                if sum(mon) <= n:
                    r[index[tuple(mon)]] += int(coef)
            rows.append(r)
    diag, rk = diagonal_factors(rows, len(gens))
    assert rk == len(gens), "group is not finite"
    exps = []
    for dd in diag:
        e = 0
        while dd % 2 == 0:
            dd //= 2
            e += 1
        assert dd == 1, "odd torsion"
        if e:
            exps.append(e)
    return sorted(exps, reverse=True)


print("\nF3. Finite-order neighbourhoods: worst point against a smooth point")
fw = lambda x0, x1, x2: x0**2 + 2*x0 + 2 + x1*x2
for n in range(0, 5):
    gw = group_of_truncation(3, [fw], n)
    gs = group_of_truncation(2, [], n)
    print("   n = %d  worst point: Z/2^e for e in %s ; smooth point: %s" % (n, gw, gs))
    check("n = %d: order of R'/m'^(n+1) is 2^C(n+3,3) = 2^%d" % (n, comb(n + 3, 3)),
          sum(gw) == comb(n + 3, 3))
    check("n = %d: order at the smooth point is the same" % n, sum(gs) == comb(n + 3, 3))
    if n >= 1:
        check("n = %d: the two additive groups differ" % n, gw != gs)

# ---------------------------------------------------------------- F4
print("\nF4. Jet order of the loop group acting on Gr_{<=(a,0)}")


class ZMod:
    """O = Z/2^N, xi = 2; elements are ints."""
    def __init__(s, N):
        s.N = N; s.mod = 2**N; s.name = "Z/2^%d (xi = 2)" % N
    def add(s, x, y): return (x + y) % s.mod
    def mul(s, x, y): return (x*y) % s.mod
    def xi_pow(s, k): return (2**k) % s.mod
    def elements_mod_xi(s, k): return list(range(2**k))      # representatives of O/xi^k
    def reduce(s, x, k): return x % (2**k)


class FMod:
    """O = F_2[t]/t^N, xi = t; elements are ints read as bit polynomials."""
    def __init__(s, N):
        s.N = N; s.mask = (1 << N) - 1; s.name = "F_2[t]/t^%d (xi = t)" % N
    def add(s, x, y): return x ^ y
    def mul(s, x, y):
        r = 0
        while y:
            if y & 1:
                r ^= x
            x = (x << 1) & s.mask
            y >>= 1
        return r & s.mask
    def xi_pow(s, k): return (1 << k) & s.mask
    def elements_mod_xi(s, k): return list(range(2**k))
    def reduce(s, x, k): return x & ((1 << k) - 1)


def lattice_data(O, aa):
    """Residues of (O/xi^a)^2 encoded as integers x*B + y; the addition table and the
    scalar action of O/xi^a; all submodules of order 2^a (the lattices of Gr_{<=(a,0)})."""
    Oa = O.__class__(aa)
    elts = Oa.elements_mod_xi(aa)
    B = len(elts)
    vecs = [(x, y) for x in elts for y in elts]
    code = {v: i for i, v in enumerate(vecs)}
    add = [[code[(Oa.add(u[0], v[0]), Oa.add(u[1], v[1]))] for v in vecs] for u in vecs]
    span = [sorted({code[(Oa.mul(r, u[0]), Oa.mul(r, u[1]))] for r in elts}) for u in vecs]
    found = set()
    n = len(vecs)
    for i in range(n):
        si = span[i]
        for j in range(i, n):
            S = frozenset(add[x][y] for x in si for y in span[j])
            if len(S) == 2**aa:
                found.add(S)
    return Oa, vecs, code, found


def acts(Oa, vecs, code, g, S):
    """image of the lattice S under g (g read modulo xi^a)"""
    out = set()
    for i in S:
        u = vecs[i]
        out.add(code[(Oa.add(Oa.mul(g[0][0], u[0]), Oa.mul(g[0][1], u[1])),
                      Oa.add(Oa.mul(g[1][0], u[0]), Oa.mul(g[1][1], u[1])))])
    return frozenset(out)


for O_cls in (ZMod, FMod):
    for aa in (1, 2, 4):
        O = O_cls(aa + 2)
        Oa, vecs, code, Ls = lattice_data(O, aa)
        check("%s, a = %d: number of lattices is 1 + 2 + ... + 2^a = %d"
              % (O.name, aa, 2**(aa + 1) - 1), len(Ls) == 2**(aa + 1) - 1)
        # A lattice L with xi^a L0 in L in L0 is the preimage of its image S in L0/xi^a L0,
        # so g acts on it through g modulo xi^a; g = 1 + xi^a Y is the identity there.
        xa = O.xi_pow(aa)
        ok_all = True
        for ys in itertools.product(O.elements_mod_xi(2), repeat=4):
            g = ((O.add(1, O.mul(xa, ys[0])), O.mul(xa, ys[1])),
                 (O.mul(xa, ys[2]), O.add(1, O.mul(xa, ys[3]))))
            gr = tuple(tuple(Oa.reduce(O.reduce(e, aa), aa) for e in row) for row in g)
            if any(acts(Oa, vecs, code, gr, S) != S for S in Ls):
                ok_all = False
        check("%s, a = %d: every g = 1 + xi^a Y (Y with entries modulo xi^2) fixes every lattice"
              % (O.name, aa), ok_all)
        g0 = ((1, Oa.reduce(O.xi_pow(aa - 1), aa)), (0, 1))
        moved = sum(1 for S in Ls if acts(Oa, vecs, code, g0, S) != S)
        print("   %s, a = %d: g = 1 + xi^(a-1) E_12 moves %d of %d lattices"
              % (O.name, aa, moved, len(Ls)))
        check("%s, a = %d: g = 1 + xi^(a-1) E_12 moves at least one lattice" % (O.name, aa),
              moved >= 1)

# the m of Fargues-Scholze VI.2.8: the largest weight of mu on Lie GL_2 = mu_1 - mu_2
for mu, aa in (((1, 0), 1), ((1, -1), 2), ((2, -2), 4), ((4, 0), 4), ((2, 0), 2)):
    check("largest weight of mu = %s on Lie GL_2 is %d, the jet order found" % (str(mu), aa),
          mu[0] - mu[1] == aa)

print("\nchecks failing: %d" % len(FAIL))
print("ALL HOLD" if not FAIL else "SOME CHECKS FAIL")
