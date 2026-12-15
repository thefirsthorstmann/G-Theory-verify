#!/usr/bin/env python3
"""Checks Proposition 9.13, Propositions 10.2 and 10.4, and Proposition 11.1(e) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

A second program; it shares no code with the first programs. All exact:
- Proposition 9.13: the naive local model of GL2 restricted from Q2(i), mu' = ((1, 0), (1, 0)), near the worst point: a
  rank-2 submodule written as a graph with matrix Y is pi-stable exactly when Y^2 + 2Y + 2 = 0; the determinant condition
  is tr Y = -2, det Y = 2, which implies pi-stability by Cayley-Hamilton; with Y = [[a, b], [c, -2 - a]] the chart is
  a^2 + 2a + 2 + bc = 0 over Z2. Its content is 1; modulo 2 it is a^2 + bc, irreducible over F2; the special fibre is
  singular at the vertex alone; the generic fibre has no singular point.
- Proposition 10.2: on Y7 = P+ u P-, with Frobenius F7 = (1 2 5)(4 8 7) on the digits, the pairs of commuting
  automorphisms with product F7 are 18, one for each element of the centralizer of F7; exactly 2 move one leg alone; on
  P+ x P- the partial Frobenii Frob x 1 and 1 x Frob induce that pair and no other.
- Proposition 10.4: F9 = (1 2 4 8 7 5) = (4 5) o F7 under the labelling d(r) = floor(10 r/7); d(7 - r) = 9 - d(r);
  F7(k) = 2k mod 9 except at k = 2 and 7. The null model: of the 40 permutations of cycle type (3, 3), exactly 3 differ
  from a fixed 6-cycle by one transposition, so a random labelling gives the relation with probability 3/40.
- Proposition 11.1(e): for k from 1 to 40, doubling has exactly two cycles on the units modulo 2^k - 1 and one modulo
  2^k + 1 at k = 3 alone.

Exit status 0 when every check holds. Runtime under one second.
"""
import sys
from itertools import permutations
from fractions import Fraction
import sympy as sp

FAIL = []


def check(name, cond):
    print(("PASS " if cond else "FAIL ") + name)
    if not cond:
        FAIL.append(name)


def chart():
    a, b, c, T = sp.symbols('a b c T')
    y11, y12, y21, y22 = sp.symbols('y11 y12 y21 y22')
    Y = sp.Matrix([[y11, y12], [y21, y22]])
    # pi acts on the Z2-basis (e1, e2, pi e1, pi e2): e_j -> pi e_j, pi e_j -> 2 pi e_j - 2 e_j (pi^2 = 2i = 2 pi - 2).
    check("pi^2 = 2 pi - 2 for pi = 1 + i", sp.expand((1 + sp.I) ** 2 - (2 * (1 + sp.I) - 2)) == 0)
    # f_j = pi e_j + sum_k Y_kj e_k.  pi f_j = 2 pi e_j - 2 e_j + sum_k Y_kj pi e_k.
    # pi f_j in F iff pi f_j = sum_l C_lj f_l with C = 2 + Y (pi e-coefficients) and then the e-coefficients
    # require -2 I = Y C, that is Y^2 + 2Y + 2 = 0.
    C = Y + 2 * sp.eye(2)
    stab = (Y * C + 2 * sp.eye(2)).applyfunc(sp.expand)
    check("pi-stability is Y^2 + 2Y + 2 = 0", stab == (Y ** 2 + 2 * Y + 2 * sp.eye(2)).applyfunc(sp.expand))
    cp = sp.expand((T * sp.eye(2) - C).det())
    target = T ** 2 - 2 * T + 2
    coeffs = sp.Poly(cp - target, T).all_coeffs()
    # charpoly(C) = target iff tr C = 2 and det C = 2
    trY, detY = Y.trace(), Y.det()
    sub = {y22: -2 - y11}
    check("tr C = 2 iff tr Y = -2", sp.expand(C.trace() - 2 - (trY + 2)) == 0)
    check("det C - 2 = det Y - 2 when tr Y = -2", sp.expand((C.det() - 2 - (detY - 2)).subs(sub)) == 0)
    ch = (Y ** 2 - trY * Y + detY * sp.eye(2)).applyfunc(sp.expand)
    check("Cayley-Hamilton: Y^2 - tr(Y) Y + det(Y) = 0", ch == sp.zeros(2))
    # with tr Y = -2 and det Y = 2, Y^2 + 2Y + 2 = Y^2 - tr(Y) Y + det(Y) = 0
    diff = (stab - ch).applyfunc(lambda e: sp.expand(e.subs(sub)))
    diff = diff.applyfunc(lambda e: sp.expand(e - 0))
    # stab - ch = (2 + trY) Y + (2 - detY) I, which vanishes on tr Y = -2, det Y = 2
    resid = (stab - ch - ((2 + trY) * Y + (2 - detY) * sp.eye(2))).applyfunc(sp.expand)
    check("stability minus Cayley-Hamilton is (2 + tr Y) Y + (2 - det Y)", resid == sp.zeros(2))
    f = sp.expand(2 - Y.subs({y11: a, y12: b, y21: c, y22: -2 - a}).det())   # det Y = 2, written as 2 - det Y = 0
    check("the chart is a^2 + 2a + 2 + bc = 0", sp.expand(f - (a ** 2 + 2 * a + 2 + b * c)) == 0)
    P = sp.Poly(f, a, b, c)
    check("content 1 (flat over Z2)", sp.gcd_list(P.coeffs()) == 1)
    f2 = sp.Poly(f, a, b, c, modulus=2)
    # a homogeneous quadric over F2 is reducible only as a product of two linear forms; try all 7 x 7 pairs
    lins = [x * a + y * b + z * c for x in (0, 1) for y in (0, 1) for z in (0, 1) if (x, y, z) != (0, 0, 0)]
    splits = [(l1, l2) for l1 in lins for l2 in lins
              if sp.Poly(sp.expand(l1 * l2 - (a ** 2 + b * c)), a, b, c, modulus=2).is_zero]
    check("modulo 2 the chart is a^2 + bc, irreducible over F2",
          sp.Poly(sp.expand(f - (a ** 2 + b * c)), a, b, c, modulus=2).is_zero and splits == [])
    grads = [sp.diff(f, v) for v in (a, b, c)]
    print("   partial derivatives:", grads)
    # special fibre over F2-bar: partials mod 2 are (0, c, b); on a^2 + bc = 0 with b = c = 0 we need a = 0.
    check("partials modulo 2 are (0, c, b)", [sp.Poly(g, a, b, c, modulus=2).as_expr() for g in grads] == [0, c, b])
    sol = sp.solve(grads, [a, b, c], dict=True)
    check("on the generic fibre the partials vanish only at a = -1, b = c = 0, which is off the chart",
          sol == [{a: -1, b: 0, c: 0}] and f.subs({a: -1, b: 0, c: 0}) == 1)


def cycles_to_perm(cycles, pts):
    p = {x: x for x in pts}
    for cyc in cycles:
        for k, x in enumerate(cyc):
            p[x] = cyc[(k + 1) % len(cyc)]
    return p


def compose(p, q):
    """(p o q)(x) = p(q(x))"""
    return {x: p[q[x]] for x in q}


def cycle_type(p):
    seen, out = set(), []
    for x in sorted(p):
        if x in seen:
            continue
        n, y = 0, x
        while y not in seen:
            seen.add(y)
            y = p[y]
            n += 1
        out.append(n)
    return tuple(sorted(out))


def partial_frobenii():
    digits = [1, 2, 4, 5, 7, 8]
    d = {r: (10 * r) // 7 for r in range(1, 7)}
    check("the digit labelling d(r) = floor(10 r / 7) gives 1, 2, 4, 5, 7, 8", [d[r] for r in range(1, 7)] == digits)
    check("d(7 - r) = 9 - d(r)", all(d[7 - r] == 9 - d[r] for r in range(1, 7)))
    F7 = {d[r]: d[(2 * r) % 7] for r in range(1, 7)}
    check("F7 = (1 2 5)(4 8 7) on the digits", F7 == cycles_to_perm([(1, 2, 5), (4, 8, 7)], digits))
    F9 = {k: (2 * k) % 9 for k in digits}
    check("F9 = (1 2 4 8 7 5)", F9 == cycles_to_perm([(1, 2, 4, 8, 7, 5)], digits))
    t45 = cycles_to_perm([(4, 5)], digits)
    check("F9 = (4 5) o F7", compose(t45, F7) == F9)
    check("F7(k) = 2k mod 9 except at k = 2 and 7", sorted(k for k in digits if F7[k] != (2 * k) % 9) == [2, 7])

    # systems of partial Frobenii on Y7 = P+ u P-: commuting automorphisms (permutations commuting with F7) with product F7
    allp = [dict(zip(digits, im)) for im in permutations(digits)]
    cent = [p for p in allp if compose(p, F7) == compose(F7, p)]
    check("the centralizer of F7 has order 18", len(cent) == 18)
    systems = []
    for b1 in cent:
        for b2 in cent:
            if compose(b1, b2) == F7 and compose(b1, b2) == compose(b2, b1):
                systems.append((b1, b2))
    check("Y7 carries 18 systems", len(systems) == 18)
    Pp, Pm = {1, 2, 5}, {4, 8, 7}

    def moves_alone(b, P, Q):
        return all(b[x] == F7[x] for x in P) and all(b[x] == x for x in Q)

    alone = [(b1, b2) for (b1, b2) in systems
             if (moves_alone(b1, Pp, Pm) and moves_alone(b2, Pm, Pp)) or (moves_alone(b1, Pm, Pp) and moves_alone(b2, Pp, Pm))]
    check("exactly 2 systems move one leg alone", len(alone) == 2)
    # the leg space P+ x P-: the canonical partial Frobenii
    pairs = [(x, y) for x in sorted(Pp) for y in sorted(Pm)]
    FA = {(x, y): (F7[x], y) for (x, y) in pairs}
    FB = {(x, y): (x, F7[y]) for (x, y) in pairs}
    check("on P+ x P- the partial Frobenii commute and compose to the Frobenius",
          all(FA[FB[q]] == FB[FA[q]] == (F7[q[0]], F7[q[1]]) for q in pairs))
    # which systems on Y7 are induced from a pair of maps of P+ x P- of product type (b on P+) x (b on P-)?
    induced = []
    for (b1, b2) in systems:
        if all(b1[x] in Pp for x in Pp) and all(b2[x] in Pp for x in Pp):
            # b1 acts on P+ by b1|P+ and on P- by b1|P-; as a map of P+ x P- it is (x, y) -> (b1 x, b1 y)
            G1 = {(x, y): (b1[x], b1[y]) for (x, y) in pairs}
            if G1 == FA or G1 == FB:
                induced.append((b1, b2))
    check("of the 18 systems, those whose factors act on P+ x P- as Frob x 1 or 1 x Frob are the 2 above",
          len(induced) == 2 and all(s in alone for s in induced))

    # null model for Proposition 10.4
    t33 = [p for p in allp if cycle_type(p) == (3, 3)]
    check("40 permutations of cycle type (3, 3)", len(t33) == 40)
    transp = [cycles_to_perm([(x, y)], digits) for i, x in enumerate(digits) for y in digits[i + 1:]]
    near = [s for s in t33 if any(compose(t, s) == F9 for t in transp)]
    check("exactly 3 of them differ from F9 by one transposition", len(near) == 3)
    anti = sorted(tuple(sorted(p)) for p in [(1, 8), (2, 7), (4, 5)])
    found = sorted(tuple(sorted(x for x in digits if compose(t, s)[x] != s[x])) for s in near for t in transp if compose(t, s) == F9)
    check("the three transpositions are the antipodal pairs of F9, {1, 8}, {2, 7}, {4, 5}", found == anti)
    # random labelling: bijections psi from residues mod 7 to units mod 9; transported doubling psi o (x2) o psi^-1
    res = list(range(1, 7))
    hits = 0
    total = 0
    for im in permutations(digits):
        psi = dict(zip(res, im))
        tr = {psi[r]: psi[(2 * r) % 7] for r in res}
        total += 1
        if any(compose(t, tr) == F9 for t in transp):
            hits += 1
    check("a random labelling gives the relation with probability 3/40", Fraction(hits, total) == Fraction(3, 40))
    print("   null: %d of %d labellings, %s" % (hits, total, Fraction(hits, total)))


def prop_11_1_e():
    def ncycles(m):
        if m == 1:
            return 1
        return sp.totient(m) // sp.n_order(2, m)
    first = [k for k in range(1, 41) if ncycles(2 ** k - 1) == 2]
    both = [k for k in first if ncycles(2 ** k + 1) == 1]
    print("   two cycles modulo 2^k - 1 at k =", first, "; and one modulo 2^k + 1 at k =", both)
    check("Proposition 11.1(e): k = 3 alone for 1 <= k <= 40", both == [3])
    check("the first condition alone holds at k = 3 and 4", first == [3, 4])
    check("at k = 4 doubling has two cycles modulo 17", ncycles(17) == 2)


def main():
    chart()
    partial_frobenii()
    prop_11_1_e()
    print()
    print("failures:", len(FAIL))
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
