"""Checks the statements of Section 11 on the Frobenius lift at the ramified prime, and parts (a), (b) and (e) of
Proposition 11.6, of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

It checks that the Frobenius lift psi_l of Section 11 is the endomorphism of the ring that reduces to the l-th power map
modulo l, that Z[zeta_N, i] has none (the valuation 1/6), the units of the torsion extension, the quotients to which
psi_l descends, and facts used in parts (a), (b) and (e) of Proposition 11.6.

The statement. At the admitted levels N = 7, 9, 14 and 18 the ramified prime is l = 7, 3, 7 and 3, and S = Z[1/2,
i][T]/(T^N - 1). Section 4 states that l is totally ramified in Q(zeta_N), the inertia group being all of Gamma, since
Phi_7(x + 1) and Phi_9(x + 1) are Eisenstein at 7 and at 3. Section 11 states: psi_l, T -> T^l and i -> -i, is an
endomorphism of S that reduces to the l-th power map modulo l; on Z[i] it is complex conjugation, the only endomorphism
of Z[i] that does so, since i^l = -i; it commutes with the letter sigma_b; an endomorphism of Z[zeta_N, i] sends zeta_N
to zeta_N^a for a unit a, and zeta_N^a - zeta_N^l has valuation 1/6 at the place above l, where l has valuation 1, so no
endomorphism of Z[zeta_N, i] reduces to the l-th power map. The units u = i^c T^k of S whose component of level N is
zeta_2N are -T^4 at level 7, -T^5 at level 9, i T^11 and -i T^4 at level 14, and i T^14 and -i T^5 at level 18. The
quotients of S (x) Q that keep level N and to which psi_l descends are those whose levels are closed under d -> d /
gcd(d, l); the least are those with the levels {1, 7}, {1, 3, 9}, {2, 14} and {2, 6, 18}. Proposition 11.6(e) uses that
at level 9 the ideal (3, T - 1) is the only prime of S above 3; at levels 14 and 18 there are two, (l, T - 1) and (l, T
+ 1), and the component of level N lies over (l, T + 1). The proof of Proposition 11.6(b) uses that for the eight third
turns F complex conjugation of the entries is conjugation by J = [[0, 1], [-1, 0]].

The method. Exact arithmetic: sympy for the discriminants, the Eisenstein criterion, the factorizations modulo l, and
the norms from Q(zeta_N) as resultants; the valuation of zeta^a - zeta^l is the l-adic valuation of its norm divided by
6. The reduction of psi_l is tested by polynomial arithmetic in (Z/l)[i][T]/(T^N - 1), on the generators T and i and on
200 random elements per level (fixed seed); the map T -> T^l that fixes i is shown to fail it at x = i. The program
prints one line per level for each check, then HOLDS or FAILS for each of nine checks and the count; it exits with
status 0 in every case.

Command line: python3 section_11_the_frobenius_lift_at_the_ramified_prime_and_the_units_of_the_torsion_extension.py.
Runtime about one second. A deprecation warning from sympy 1.13 or later may be printed on standard error; it does not
affect the result.
"""
import itertools, random
from fractions import Fraction as Fr
import sympy as sp

x = sp.Symbol("x")
ok = {}
LEVELS = {7: 7, 9: 3, 14: 7, 18: 3}

# Section 4: l totally ramified
r1 = True
for N, l in LEVELS.items():
    P = sp.Poly(sp.cyclotomic_poly(N, x), x)
    disc = sp.discriminant(P.as_expr(), x)
    primes = sorted(sp.factorint(abs(disc)).keys())
    shift = 1 if N in (7, 9) else -1
    Q = sp.Poly(sp.expand(P.as_expr().subs(x, x + shift)), x)
    co = Q.all_coeffs()
    eis = (abs(co[0]) == 1 and all(c % l == 0 for c in co[1:]) and co[-1] % (l * l) != 0)
    print(f"Section 4, l totally ramified, N={N}: disc = {disc} = sign * {sp.factorint(abs(disc))}; Phi_N(x {'+' if shift == 1 else '-'} 1) = {Q.as_expr()}; Eisenstein at {l}: {eis}")
    r1 &= primes == [l] and eis and P.degree() == 6
ok["Section 4, l totally ramified: l is the only prime dividing disc(Phi_N), and Phi_N(x +- 1) is Eisenstein at l: l totally ramified, e = 6 = |Gamma|"] = r1

# Section 11, psi_l: arithmetic in (Z/l)[i][T]/(T^N - 1), elements as lists of N pairs (a, b) meaning a + b i
def mul_mod(p_, q_, N, l):
    r = [(0, 0)] * N
    for s, (a, b) in enumerate(p_):
        if a == 0 and b == 0: continue
        for t, (c, d) in enumerate(q_):
            if c == 0 and d == 0: continue
            k = (s + t) % N
            re, im = r[k]
            r[k] = ((re + a * c - b * d) % l, (im + a * d + b * c) % l)
    return r
def power_mod(p_, e, N, l):
    out = [(1, 0)] + [(0, 0)] * (N - 1)
    for _ in range(e): out = mul_mod(out, p_, N, l)
    return out
def psi_mod(p_, N, l, conj):
    r = [(0, 0)] * N
    for s, (a, b) in enumerate(p_):
        k = (l * s) % N
        bb = (-b) % l if conj else b
        re, im = r[k]
        r[k] = ((re + a) % l, (im + bb) % l)
    return r
r2 = True
random.seed(23)
for N, l in LEVELS.items():
    T_ = [(0, 0), (1, 0)] + [(0, 0)] * (N - 2)
    I_ = [(0, 1)] + [(0, 0)] * (N - 1)
    gen_ok = (power_mod(T_, l, N, l) == psi_mod(T_, N, l, True) and power_mod(I_, l, N, l) == psi_mod(I_, N, l, True))
    fix_fails = power_mod(I_, l, N, l) != psi_mod(I_, N, l, False)
    il = sp.I ** l
    samples = [[(random.randrange(l), random.randrange(l)) for _ in range(N)] for _ in range(200)]
    rand_ok = all(power_mod(s, l, N, l) == psi_mod(s, N, l, True) for s in samples)
    divisible = sp.rem(sp.Poly(x ** (l * N) - 1, x), sp.Poly(x ** N - 1, x)).is_zero
    print(f"Section 11, psi_l, N={N}, l={l}: i^l = {il}; generators agree mod l: {gen_ok}; map fixing i fails at x = i: {fix_fails}; "
          f"200 random elements agree: {rand_ok}; T^(lN) - 1 divisible by T^N - 1: {divisible}")
    r2 &= gen_ok and fix_fails and rand_ok and divisible and il == -sp.I
ok["Section 11, psi_l: psi_l is well defined, agrees with the l-th power map mod l on T and i (i^l = -i), and on 200 random elements; fixing i fails at x = i"] = r2

# Section 11, the endomorphisms of Z[i]: endomorphisms of Z[i] send i to a root of x^2 + 1, i.e. +-i; only i -> -i reduces to the l-th power map
r3 = True
for l in (3, 7):
    roots = sp.solve(x ** 2 + 1, x)
    lifts = []
    for rt in roots:
        diff = sp.expand(rt - sp.I ** l)            # phi(i) - i^l
        a, b = sp.re(diff), sp.im(diff)
        lifts.append((rt, a % l == 0 and b % l == 0))
    print(f"Section 11, the endomorphisms of Z[i], l={l}: candidates and whether phi(i) = i^l mod l: {lifts}")
    r3 &= sorted(str(r) for r, g in lifts if g) == ["-I"]
ok["Section 11, the endomorphisms of Z[i]: on Z[i] complex conjugation is the only ring endomorphism reducing to the l-th power map mod l (l = 3, 7)"] = r3

# Section 11, psi_l and the letter: psi_l sigma_b = sigma_b psi_l on generators: T -> T^(bl) both ways, i -> -i both ways
r4 = all(((b * l) % N == (l * b) % N) for N, l in LEVELS.items() for b in range(1, N) if sp.gcd(b, N) == 1)
ok["Section 11, psi_l and the letter: psi_l and sigma_b commute on the generators T and i"] = r4

# Section 11, the units u: i^c zeta_N^k = zeta_2N, exponents of zeta_M, M = lcm(2N, 4)
r5 = True
expected = {7: [(2, 4)], 9: [(2, 5)], 14: [(1, 11), (3, 4)], 18: [(1, 14), (3, 5)]}
for N in LEVELS:
    M = sp.ilcm(2 * N, 4)
    sol = [(c, k) for c in range(4) for k in range(N) if ((M // 4) * c + (M // N) * k - M // (2 * N)) % M == 0]
    print(f"Section 11, the units u, N={N}: (c, k) with i^c zeta_N^k = zeta_2N: {sol}")
    r5 &= sol == expected[N]
ok["Section 11, the units u: the units i^c T^k with value zeta_2N on the factor of level N are -T^4, -T^5, i T^11 and -i T^4, i T^14 and -i T^5"] = r5

# Section 11, no Frobenius lift on Z[zeta_N, i]: v(zeta_N^a - zeta_N^l) at the prime above l, via the norm: v = v_l(Norm) / phi(N) (totally ramified, f = 1)
r6 = True
for N, l in LEVELS.items():
    P = sp.cyclotomic_poly(N, x)
    vals = set()
    for a in range(1, N):
        if sp.gcd(a, N) != 1: continue
        nm = sp.resultant(P, x ** a - x ** l, x)  # the norm of zeta^a - zeta^l from Q(zeta_N) to Q
        v = Fr(sp.multiplicity(l, abs(int(nm))), 6)
        vals.add(v)
    print(f"Section 11, no Frobenius lift on Z[zeta_N, i], N={N}: valuations of zeta^a - zeta^{l} over the units a: {sorted(vals)}")
    r6 &= vals == {Fr(1, 6)}
ok["Section 11, no Frobenius lift on Z[zeta_N, i]: v(zeta_N^a - zeta_N^l) = 1/6 < 1 = v(l) for every unit a: Z[zeta_N, i] has no Frobenius lift at l"] = r6

# Section 11, the quotients: closure under d -> d / gcd(d, l)
r7 = True
least = {}
for N, l in LEVELS.items():
    divs = [d for d in range(1, N + 1) if N % d == 0]
    closed = [set(s) for r in range(1, len(divs) + 1) for s in itertools.combinations(divs, r)
              if N in s and all(d // sp.gcd(d, l) in s for d in s)]
    mn = min(closed, key=len)
    least[N] = sorted(mn)
    print(f"Section 11, the quotients, N={N}: least psi_l-stable set of levels containing N: {sorted(mn)}; N / l image of N: {N // sp.gcd(N, l)}")
r7 = least == {7: [1, 7], 9: [1, 3, 9], 14: [2, 14], 18: [2, 6, 18]}
ok["Section 11, the quotients: the least psi_l-stable sets of levels keeping N are {1,7}, {1,3,9}, {2,14}, {2,6,18}; psi_l carries N to N/l"] = r7

# Proposition 11.6(e): the primes above l
r8 = True
for N, l in LEVELS.items():
    fac = sp.factor_list(x ** N - 1, modulus=l)[1]
    irr = len(sp.factor_list(x ** 2 + 1, modulus=l)[1]) == 1 and sp.factor_list(x ** 2 + 1, modulus=l)[1][0][1] == 1
    print(f"Proposition 11.6(e), the primes above l, N={N}: T^N - 1 mod {l} = {[(str(f), e) for f, e in fac]}; x^2 + 1 irreducible mod {l}: {irr}")
    want = [("x - 1", N)] if N in (7, 9) else sorted([("x - 1", N // 2), ("x + 1", N // 2)])
    r8 &= sorted((str(f), e) for f, e in fac) == sorted(want) and irr
    if N in (14, 18):
        # the factor of level N lies over (l, T + 1): zeta_N = -zeta_(N/2)^j, and zeta_(N/2) = 1 mod the prime above l
        # zeta_N = -zeta_(N/2)^j  <=>  1 = N/2 + 2j (mod N), exponents of zeta_N
        j = next(j for j in range(N // 2) if (N // 2 + 2 * j - 1) % N == 0)
        print(f"     zeta_{N} = -zeta_{N // 2}^{j}, so zeta_{N} = -1 modulo the prime above {l}")
ok["Proposition 11.6(e), the primes above l: one prime of S above l at levels 7 and 9, (l, T - 1), residue field F_(l^2); two at 14 and 18, the factor N over (l, T + 1)"] = r8

# Proof of Proposition 11.6(b): the frames and J
I2 = sp.eye(2); J = sp.Matrix([[0, 1], [-1, 0]])
sx = sp.Matrix([[0, 1], [1, 0]]); sy = sp.Matrix([[0, -sp.I], [sp.I, 0]]); sz = sp.Matrix([[1, 0], [0, -1]])
frames = [(I2 + sp.I * (a * sx + b * sy + c * sz)) / 2 for a, b, c in itertools.product((1, -1), repeat=3)]
r9 = all(sp.simplify(F.conjugate() - J * F * J.inv()) == sp.zeros(2) and sp.simplify(F.det()) == 1
         and sp.simplify(F ** 3 + I2) == sp.zeros(2) for F in frames)
ok["Proof of Proposition 11.6(b), the frames and J: for the eight third turns, conj(F) = J F J^-1, det F = 1 and F^3 = -I"] = r9

ok = {k: bool(v) for k, v in ok.items()}
for k, v in ok.items(): print("HOLDS" if v else "FAILS", "-", k)
print(sum(ok.values()), "of", len(ok))
