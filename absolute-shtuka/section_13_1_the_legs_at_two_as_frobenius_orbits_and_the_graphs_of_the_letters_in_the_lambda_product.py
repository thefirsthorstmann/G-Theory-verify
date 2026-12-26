#!/usr/bin/env python3
"""The legs at 2 as Frobenius orbits on the primitive roots, and the graphs of the letters in Borger's product of
Spec Z[mu_N] with itself: Propositions 13.1.45 to 13.1.47 (25 December 2026).

The program checks the six marks of 1/7 (Part A) and the arithmetic of Propositions 13.1.45 (Part B), 13.1.46
(Part C) and 13.1.47 (Part D).

Builds on: Propositions 9.29, 10.2 and 13.1.6, and Propositions 13.1.45 to 13.1.47 and the open problem that
follows them.

Pinned, all exact:
  A  The six marks. The residues 10^k mod 7 are 1, 3, 2, 6, 4, 5 and the digits of 1/7 are 1, 4, 2, 8, 5, 7. Under
     residue -> digit, multiplication by 3 is the shift (1 4 2 8 5 7), multiplication by 2 is (1 2 5)(4 8 7), by 5 is the
     reversed 6-cycle, by 4 is (1 5 2)(4 7 8). The turning points of the shift alternate between {1, 2, 5} and {4, 8, 7}.
     At level 9 multiplication by 2 on the residues prime to 9 is one 6-cycle (1 2 4 8 7 5).
  B  Orbits and primes. For p in {2, 3, 13, 29, 43}, the orbits of multiplication by p on (Z/7)^x number 6/ord_7(p), and
     Phi_7 mod p has exactly that many irreducible factors (the primes of Z[zeta_7] over p). Phi_9 mod 2 is irreducible.
     Phi_7 = (T^3 + T + 1)(T^3 + T^2 + 1) mod 2.
  C  The legs lie over 2 only. N(1 + i) = 2, so u - (1 + i) has a unit constant term at every prime not over 2.
  D  Borger's product of Spec Z[mu_7] with itself. Phi_7(y) = prod_a (y - x^a) modulo Phi_7(x), and x^a - x^b has norm a
     power of 7 for a != b, so over Z[1/7] the product is the disjoint union of the six graphs y = x^a. The pair of places
     (P+, P-) over 2 lies on the graphs with a in {3, 5, 6}, the pair (P+, P+) on those with a in {1, 2, 4}. The partial
     Frobenius psi_2 (x) 1 carries the graph of b to the graph of b/2: it cycles 3 -> 5 -> 6 and 1 -> 4 -> 2, while
     psi_2 (x) psi_2 fixes every graph. At level 9 every graph passes through (P, P).

Section 10 flags: 142857 and its digits are the marks themselves; 7 and 9 are the levels; 6 = phi(7) = phi(9). None is
read beyond the statements above.

READING, open (may or may not be physics in terms of our current understanding): the author's, that each turn of the line is a
bounce at a self-imposed limit and the legs are the two interleaved classes of bounces; not used in any check.
"""
import time

import sympy as sp

T0 = time.time()
FAILS = []


def check(cond, text):
    tag = "PASS" if cond else "FAIL"
    print("  %s  %s" % (tag, text))
    if not cond:
        FAILS.append(text)


def cycles(perm, elems):
    seen, out = set(), []
    for e in elems:
        if e in seen:
            continue
        c, x = [], e
        while x not in seen:
            seen.add(x)
            c.append(x)
            x = perm[x]
        out.append(tuple(c))
    return out


# ---------------------------------------------------------------- A. the six marks
print("== A. the six marks of 1/7 and multiplication by p")
res = [pow(10, k, 7) for k in range(6)]
dig = [int(c) for c in "142857"]
r2d = dict(zip(res, dig))
mul = lambda a: {r2d[r]: r2d[(a * r) % 7] for r in res}
c3 = cycles(mul(3), [1])
c2 = cycles(mul(2), [1, 4])
c5 = cycles(mul(5), [1])
c4 = cycles(mul(4), [1, 4])
alt = all((dig[k] in (1, 2, 5)) != (dig[(k + 1) % 6] in (1, 2, 5)) for k in range(6))
res9 = [r for r in range(1, 9) if r % 3]
c9 = cycles({r: (2 * r) % 9 for r in res9}, [1])
check(res == [1, 3, 2, 6, 4, 5] and c3 == [(1, 4, 2, 8, 5, 7)] and c2 == [(1, 2, 5), (4, 8, 7)]
      and c5 == [(1, 7, 5, 8, 2, 4)] and c4 == [(1, 5, 2), (4, 7, 8)] and alt and c9 == [(1, 2, 4, 8, 7, 5)],
      "x3 = %s (the shift), x2 = %s, x5 = %s (reversed), x4 = %s; turning points alternate between {1,2,5} and "
      "{4,8,7}; level 9, x2 = %s" % (c3, c2, c5, c4, c9))
print()

# ---------------------------------------------------------------- B. orbits and primes over p
print("== B. orbits of multiplication by p and the primes of Z[zeta_N] over p")
T = sp.symbols("T")
rows, ok = [], True
for p in (2, 3, 13, 29, 43):
    orb = len(cycles({r: (p * r) % 7 for r in range(1, 7)}, list(range(1, 7))))
    nf = len(sp.factor_list(sp.cyclotomic_poly(7, T), modulus=p)[1])
    pred = 6 // sp.n_order(p, 7)
    ok &= (orb == nf == pred)
    rows.append((p, orb, nf))
f2 = sp.factor_list(sp.cyclotomic_poly(7, T), modulus=2)[1]
facs = sorted(tuple(int(c) % 2 for c in sp.Poly(f, T, modulus=2).all_coeffs()) for f, e in f2)
irr9 = sp.Poly(sp.cyclotomic_poly(9, T), T, modulus=2).is_irreducible
check(ok and irr9 and facs == sorted([(1, 0, 1, 1), (1, 1, 0, 1)]),
      "(p, orbits, factors of Phi_7 mod p) = %s, all equal to 6/ord_7(p); Phi_7 mod 2 = %s; Phi_9 irreducible mod 2"
      % (rows, facs))
print()

# ---------------------------------------------------------------- C. the legs lie over 2
print("== C. the leg ideal (u - (1 + i))")
check(sp.expand((1 + sp.I) * (1 - sp.I)) == 2,
      "N(1 + i) = 2: at every prime not over 2 the constant term -(1 + i) of u - (1 + i) is a unit, so the twist has no leg there")
print()

# ---------------------------------------------------------------- D. the product of Spec Z[mu_7] with itself over F_1
print("== D. Borger's product of Spec Z[mu_7] with itself")
x, y = sp.symbols("x y")
phi7 = sp.cyclotomic_poly(7, x)
prod = sp.expand(sp.prod([y - x**a for a in range(1, 7)]))
diffp = sp.expand(prod - sp.cyclotomic_poly(7, y))
red = sp.Poly(diffp, y)
split_ok = all(sp.rem(c, phi7, x) == 0 for c in red.all_coeffs())
norms_ok = True
for a in range(1, 7):
    for b in range(1, 7):
        if a != b:
            nrm = sp.resultant(phi7, x**a - x**b, x)
            n = abs(int(nrm))
            while n % 7 == 0 and n > 1:
                n //= 7
            norms_ok &= (n == 1)
# the places over 2: roots of T^3 + T + 1 are zeta^{1,2,4} for a suitable zeta, those of T^3 + T^2 + 1 are zeta^{3,6,5}
Pplus = {1, 2, 4}
exch = sorted(a for a in range(1, 7) if {(a * r) % 7 for r in Pplus} == {3, 5, 6})
keep = sorted(a for a in range(1, 7) if {(a * r) % 7 for r in Pplus} == Pplus)
inv2 = pow(2, -1, 7)
part = {b: (b * inv2) % 7 for b in range(1, 7)}
part_cycles = cycles(part, [3, 1])
full_fixed = all((2 * b * inv2) % 7 == b for b in range(1, 7))
# level 9: the one place over 2 is fixed by every letter
res9u = [r for r in range(1, 9) if r % 3]
level9_all = all({(a * r) % 9 for r in res9u} == set(res9u) for a in res9u)
check(split_ok and norms_ok and exch == [3, 5, 6] and keep == [1, 2, 4] and part_cycles == [(3, 5, 6), (1, 4, 2)]
      and full_fixed and level9_all,
      "Phi_7(y) = prod (y - x^a) mod Phi_7(x); norms of x^a - x^b are powers of 7; (P+, P-) lies on the graphs %s, "
      "(P+, P+) on %s; psi_2 (x) 1 cycles the graphs %s; psi_2 (x) psi_2 fixes each; at level 9 all graphs pass through (P, P)"
      % (exch, keep, part_cycles))
print()
print("FAILS %d" % len(FAILS))
for f_ in FAILS:
    print("  " + f_)
print("time %.1f s" % (time.time() - T0))
