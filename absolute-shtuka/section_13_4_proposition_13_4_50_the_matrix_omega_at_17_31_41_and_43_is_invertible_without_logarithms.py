"""The matrix Omega at 17, 31, 41 and 43 is invertible, without discrete logarithms.

Statements checked (the proofs by hand are in the paper).

(S1) The ideal of relations.  With f, g, M = 2^f - 1 and a generator w of the classes with
     w^g = 2, a product prod_j gamma_(w^j)^(H_j) depends only on the element sum_j H_j x^j of
     Lambda_p = (Z/M)[x]/(x^g - 2), and the Galois map z -> z^w multiplies that element by x.
     Checked here on the classes themselves: the classes of x.H are w times the classes of H.

(S2) The tests.  If the ideal R of relations is not 0, then for some prime l dividing M and
     some irreducible factor pi of x^g - 2 modulo l, R contains every element (M/l).c.u with
     c = (x^g - 2)/pi and u arbitrary.  The program lists, for each pair (l, pi), the member of
     that minimal ideal with the fewest binomials, written with whole exponents on one side or
     on two sides, and decides it:
        - one side, w binomials, 2^w < p - 1: the product has fewer than p - 1 terms, so it is
          not 1 (the count of terms; no arithmetic);
        - two sides, w+ and w- binomials, 2^(w+) + 2^(w-) < p: the two expansions would have to
          be equal term by term; their supports are printed and differ.
     In every case the product is also evaluated in F_2[z]/(z^p - 1) and compared with 1.

(S3) An independent confirmation that R = 0 at the four primes: every nonzero vector of
     (M/l).(Z/l)^g, for every l, is tested directly and none is a relation.  This uses no
     discrete logarithm either.

(S4) Control: at p = 37 the same test finds the relation gamma_1^((2^18 - 1)/3) = 1.

Exact arithmetic throughout.  Run time under two minutes.
"""
import sys
import time
from itertools import product

from sympy import Poly, symbols, factorint, GF
import section_13_4_library_the_class_sums_and_the_exact_test_of_closing_at_an_odd_prime as C
import section_13_4_library_the_relations_among_the_binomials_as_an_ideal as R

t0 = time.time()
ok = True
x = symbols("x")


def irreducible_factors(g, l):
    P = Poly(x**g - 2, x, modulus=l, symmetric=False)
    c, fl = P.factor_list()
    return P, [(fac, mult) for fac, mult in fl]


def poly_coeffs_low_first(P, g, l):
    co = [int(c) % l for c in P.all_coeffs()][::-1]
    return co + [0] * (g - len(co))


def reduce_mod_xg_minus_2(co, g, l):
    """co: coefficients low first of a polynomial over F_l; reduce modulo x^g - 2"""
    co = list(co)
    while len(co) > g:
        top = co.pop()
        co[len(co) - g] = (co[len(co) - g] + 2 * top) % l
    return [c % l for c in co] + [0] * (g - len(co))


def polymul(a, b, l):
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                out[i + j] = (out[i + j] + ai * bj) % l
    return out


def best_member(p, f, g, M, w, l, cof, degpi):
    """over the nonzero members c.u of the minimal ideal, and over the choice of side for each
    coefficient, minimise 2^(w+) + 2^(w-); ties go to the one-sided form"""
    best = None
    for u in product(range(l), repeat=degpi):
        if not any(u):
            continue
        v = reduce_mod_xg_minus_2(polymul(cof, list(u), l), g, l)
        assert any(v)
        nz = [j for j in range(g) if v[j]]
        for sides in product((1, -1), repeat=len(nz)):
            Hp = [0] * g
            Hm = [0] * g
            for j, s in zip(nz, sides):
                if s == 1:
                    Hp[j] = (M // l) * v[j] % M
                else:
                    Hm[j] = (M // l) * (l - v[j]) % M
            wp, wm = R.weight(Hp, M), R.weight(Hm, M)
            if wp == 0:      # put a one-sided form on the plus side
                continue
            cost = (2**wp + (2**wm if wm else 0), wm, wp)
            if best is None or cost < best[0]:
                best = (cost, v, Hp, Hm, wp, wm)
    return best


def signed_sums(classes, p):
    """the residues +-t_1 +- ... +- t_k, as a sorted list with multiplicity"""
    sums = [0]
    for t in classes:
        sums = [s + t for s in sums] + [s - t for s in sums]
    return sorted(s % p for s in sums)


for p in (17, 31, 41, 43):
    f, g, M, n, w = R.setup(p)
    reps = [C.cls(pow(w, j, p), p) for j in range(g)]
    print(f"p = {p}: f = {f}, g = {g}, M = 2^f - 1 = {M} = {dict(factorint(M))}, "
          f"generator w = {w} (w^g = {pow(w, g, p)} mod p), classes w^j: {reps}")

    # (S1) the classes of x.H are w times the classes of H
    s1 = True
    import random
    rnd = random.Random(20261227 + p)
    for _ in range(200):
        H = [rnd.randrange(M) for _ in range(g)]
        a = sorted(R.classes_of_vector(p, w, f, M, R.lambda_mul_x(H, M)))
        b = sorted(C.cls(w * t, p) for t in R.classes_of_vector(p, w, f, M, H))
        # equal as multisets up to the Frobenius identity gamma_t^(2^f) = gamma_t, which the
        # reduction of 2H modulo M uses; compare the elements of A_p instead when they differ
        if a != b:
            ea = C.product_of_gammas(a, p)
            eb = C.product_of_gammas(b, p)
            s1 &= C.is_zero_in_A(ea ^ eb, p)
    ok &= s1
    print(f"   (S1) x acts as the Galois map z -> z^w on 200 random exponent vectors: {s1}")

    # (S2) the tests, one for each prime l and each irreducible factor of x^g - 2 modulo l
    for l, e in sorted(factorint(M).items()):
        if e != 1:
            print(f"   l = {l}: exponent {e} > 1, not treated here")
            ok = False
            continue
        P, facs = irreducible_factors(g, l)
        sqfree = all(mult == 1 for _, mult in facs)
        print(f"   l = {l}: x^{g} - 2 = " + " * ".join(f"({fac.as_expr()})" + (f"^{m}" if m > 1 else "") for fac, m in facs)
              + f"  (mod {l}); squarefree: {sqfree}")
        ok &= sqfree
        for fac, mult in facs:
            cofP = P.quo(fac)
            cof = poly_coeffs_low_first(cofP, g, l)
            degpi = fac.degree()
            cost, v, Hp, Hm, wp, wm = best_member(p, f, g, M, w, l, cof, degpi)
            cp = R.classes_of_vector(p, w, f, M, Hp)
            cm = R.classes_of_vector(p, w, f, M, Hm)
            ep = C.product_of_gammas(cp, p)
            em = C.product_of_gammas(cm, p)
            is_rel = C.is_zero_in_A(ep ^ em, p) if wm else C.is_one_in_A(ep, p)
            ok &= (not is_rel)
            print(f"      factor ({fac.as_expr()}): member v = {v} (coefficients of x^0..x^{g-1} mod {l}),"
                  f" exponents (M/l).v on the left: {Hp}, on the right: {Hm}")
            if wm == 0:
                bycount = 2**wp < p - 1
                print(f"         one side: the product of gamma over the classes {cp} ({wp} binomials,"
                      f" 2^{wp} = {2**wp} terms against p - 1 = {p - 1}); by the count of terms: {bycount};"
                      f" evaluated: equals 1 in A_p: {is_rel}")
                ok &= bycount
            else:
                small = 2**wp + 2**wm < p
                sp, sm = signed_sums(cp, p), signed_sums(cm, p)
                print(f"         two sides: gamma over {cp} against gamma over {cm}"
                      f" ({2**wp} + {2**wm} = {2**wp + 2**wm} terms, below p = {p}: {small});")
                print(f"            signed sums on the left:  {sp}")
                print(f"            signed sums on the right: {sm}")
                print(f"            supports modulo 2: left {C.support(ep, p)}, right {C.support(em, p)};"
                      f" equal in A_p: {is_rel}")
                ok &= small

    # (S3) independent confirmation: no nonzero vector of (M/l)(Z/l)^g is a relation
    for l, e in sorted(factorint(M).items()):
        found = 0
        tested = 0
        for v in product(range(l), repeat=g):
            if not any(v):
                continue
            tested += 1
            H = [(M // l) * vj % M for vj in v]
            if R.vector_is_relation(p, w, f, M, H):
                found += 1
        ok &= (found == 0)
        print(f"   (S3) l = {l}: {tested} nonzero vectors of (M/l)(Z/l)^g tested directly, relations found: {found}")
    print()

# (S4) control at 37
p = 37
f, g, M, n, w = R.setup(p)
H = [M // 3]
rel = R.vector_is_relation(p, w, f, M, H)
cl = R.classes_of_vector(p, w, f, M, H)
ok &= rel and g == 1 and f == 18
print(f"(S4) control, p = 37: f = {f}, g = {g}; gamma_1^((2^18 - 1)/3) is the product over the classes"
      f" {cl} ({len(cl)} binomials); it equals 1 in A_37: {rel}")
H7 = [M // 7]
rel7 = R.vector_is_relation(p, w, f, M, H7)
ok &= (not rel7)
print(f"     and gamma_1^((2^18 - 1)/7) equals 1: {rel7}")

print()
print("ALL HOLD:", ok)
print(f"({time.time() - t0:.1f} s)")
sys.exit(0 if ok else 1)
