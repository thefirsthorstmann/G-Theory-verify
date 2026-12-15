"""Checks Propositions 9.1, 9.4, 9.8 and 9.9, and Propositions 11.1 and 11.2 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

A second program, with its own polynomial arithmetic over F_2 (no sympy factorization); it shares no code with the first
programs. Each check is labelled with the statement it bears on.
- Prop 9.1: the places over 2 are the factors of Phi_N modulo 2, 2, 1, 2, 1 at 7, 9, 14, 18, equal to the doubling cycles
  and to phi/ord_2 at every odd N < 100; the decomposition group of a place over 2 at 28; every admitted letter at 7 and
  14 exchanges the two places and every admitted letter at 9 and 18 keeps the one.
- Prop 9.9: Z_2 (x) Z[zeta_N] has 2^g idempotents (Hensel lifting of those of F_2[x]/Phi_N); a -> a^2 fixes every
  idempotent; at 7 and 14 every admitted letter exchanges the two primitive idempotents, at 9 and 18 it fixes the one; the
  letter's fixed ring modulo 2 is F_2 at every admitted pair.
- Prop 9.8: with tau = sigma_b the prime 2 is a point of degree d = log_b 2 mod 6, and gcd(d, 6) equals the number of
  places at all eight admitted pairs.
- Prop 9.4: whether the letter is the Frobenius at 2, its inverse, or neither, at the eight pairs; the orders of 10 and 2
  modulo 7 and 9.
- Prop 11.1: 1/7 and 1/9 in base 2 and the carries of the doubling; the doubling cycles modulo 7 and 9; the tick at 7 in
  three binary places; 2 = ((1 + sqrt-7)/2)((1 - sqrt-7)/2) and the mirror against the doubling group; k = 3 from 1 to 40.
- Prop 11.2: over odd N from 3 to 99, the count of doubling cycles and whether the mirror lies in the doubling group.

Exit status 0 when every check holds. Runtime under one second.
"""
import math, sys, time
T0 = time.time()
OUT = []
def claim(tag, text, ok):
    OUT.append(bool(ok)); print(f"{'HOLDS' if ok else 'FAILS'}  [{tag}] {text}")

# ------------------------------------------------------------------ F_2[x] as integers (bit i = coefficient of x^i)
def pdeg(a): return a.bit_length() - 1
def pmul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return r
def pmod(a, m):
    dm = pdeg(m)
    while a and pdeg(a) >= dm: a ^= m << (pdeg(a) - dm)
    return a
def pgcd(a, b):
    while b: a, b = b, pmod(a, b)
    return a
def pdivexact(a, m):
    q = 0; dm = pdeg(m)
    while a and pdeg(a) >= dm:
        s = pdeg(a) - dm; q |= 1 << s; a ^= m << s
    assert a == 0
    return q
def ppow_mod(a, e, m):
    r, a = 1, pmod(a, m)
    while e:
        if e & 1: r = pmod(pmul(r, a), m)
        a = pmod(pmul(a, a), m); e >>= 1
    return r
def compose_mod(f, g, m):                                    # f(g(x)) mod m
    r, pw = 0, 1
    for i in range(pdeg(f) + 1):
        if (f >> i) & 1: r ^= pw
        pw = pmod(pmul(pw, g), m)
    return pmod(r, m)
def is_irreducible(f):
    d = pdeg(f)
    for g in range(2, 1 << (d // 2 + 1)):
        if pdeg(g) >= 1 and pdeg(g) <= d // 2 and pmod(f, g) == 0: return False
    return True
def factor(f):                                               # trial division by irreducibles, fine for degree <= 12
    out, g = [], 2
    while pdeg(f) > 0:
        if pdeg(g) > pdeg(f): out.append(f); break
        if is_irreducible(g) and pmod(f, g) == 0:
            out.append(g); f = pdivexact(f, g)
        else: g += 1
    return sorted(out)
def cyclotomic_mod2(n):                                       # x^n - 1 = prod over d | n of Phi_d, by exact division over F_2
    cache = {}
    def phi_d(d):
        if d in cache: return cache[d]
        p = (1 << d) | 1                                      # x^d + 1 = x^d - 1 over F_2
        for e in range(1, d):
            if d % e == 0: p = pdivexact(p, phi_d(e))
        cache[d] = p; return p
    return phi_d(n)
def units(n): return [u for u in range(1, n) if math.gcd(u, n) == 1]
def ordmod(b, n):
    k, y = 1, b % n
    while y != 1: y = y * b % n; k += 1
    return k
def phi(n): return len(units(n)) if n > 1 else 1
odd = lambda n: n // 2 if n % 2 == 0 else n
pbits = lambda f: ' + '.join(('x^%d' % i if i > 1 else ('x' if i == 1 else '1')) for i in range(pdeg(f), -1, -1) if (f >> i) & 1)

# ------------------------------------------------------------------ Proposition 9.1: places over 2 as factors of Phi_N mod 2
ADM = [(7, 3), (7, 5), (9, 2), (9, 5), (14, 3), (14, 5), (18, 5), (18, 11)]
fac = {N: factor(cyclotomic_mod2(N)) for N in (7, 9, 14, 18)}
for N in (7, 9, 14, 18): print(f"   Phi_{N} mod 2 = " + ' * '.join('(' + pbits(f) + ')' for f in fac[N]))
def count_factors(f):                                        # distinct-degree factorization of a squarefree f over F_2
    total, h, d, rest = 0, 0b10, 0, f
    while pdeg(rest) > 0:
        d += 1
        h = pmod(pmul(h, h), f)                              # x^(2^d) mod f
        g = pgcd(rest, h ^ 0b10)                             # gcd(rest, x^(2^d) - x)
        if pdeg(g) > 0:
            total += pdeg(g) // d; rest = pdivexact(rest, g)
        if 2 * (d + 1) > pdeg(rest) and pdeg(rest) > 0:
            total += 1; break
    return total
assert [count_factors(cyclotomic_mod2(N)) for N in (7, 9, 14, 18)] == [len(fac[N]) for N in (7, 9, 14, 18)]
gen_ok = all(count_factors(cyclotomic_mod2(n)) == phi(n) // ordmod(2, n) for n in range(3, 100, 2))
cosets = {N: len({frozenset(u * pow(2, k, odd(N)) % odd(N) for k in range(6)) for u in units(odd(N))}) for N in (7, 9, 14, 18)}
claim("Prop 9.1", f"the places over 2 (factors of Phi_N mod 2) number {[len(fac[N]) for N in (7, 9, 14, 18)]} at 7, 9, 14, 18, "
      f"equal to the doubling cycles {[cosets[N] for N in (7, 9, 14, 18)]} and to phi/ord_2 at every odd N < 100: {gen_ok}; "
      "Phi_7 = Phi_14 = (x^3+x+1)(x^3+x^2+1), Phi_9 = Phi_18 = x^6+x^3+1",
      [len(fac[N]) for N in (7, 9, 14, 18)] == [2, 1, 2, 1] == [cosets[N] for N in (7, 9, 14, 18)] and gen_ok
      and fac[7] == fac[14] == [0b1011, 0b1101] and fac[9] == fac[18] == [0b1001001])

# ------------------------------------------------------------------ Proposition 9.1, at 28: the decomposition group of 2 modulo 28
f_plus = 0b1011                                               # x^3 + x + 1, the place P+
def keeps(u, n, f):                                           # sigma_u maps the roots of f to roots of f (x -> x^u mod f)
    return compose_mod(f, ppow_mod(0b10, u % n, f), f) == 0
D28 = sorted(u for u in units(28) if keeps(u, 7, f_plus))     # i -> +-i fixes the ideal (1 + i)
claim("Prop 9.1, at 28", f"the decomposition group of a place over 2 in Q(zeta_28) is {D28}", D28 == [1, 9, 11, 15, 23, 25])

# ------------------------------------------------------------------ Proposition 9.1: what each admitted letter does to the places
def action(N, b):
    fs = fac[N]; n = odd(N); u = b % n
    perm = []
    for f in fs:
        img = [g for g in fs if compose_mod(g, ppow_mod(0b10, u, f), f) == 0]
        perm.append(fs.index(img[0]))
    return perm
acts = {(N, b): action(N, b) for N, b in ADM}
print(f"   letter's permutation of the places: {acts}")
claim("Prop 9.1, letters", "every admitted letter at 7 and 14 exchanges the two places; every admitted letter at 9 and 18 keeps the one",
      all(acts[(N, b)] == [1, 0] for N, b in ADM if N in (7, 14)) and all(acts[(N, b)] == [0] for N, b in ADM if N in (9, 18)))

# ------------------------------------------------------------------ Prop 9.9(a), (b): idempotents, the absolute Frobenius and the letter
def ring_elems(m): return range(1 << pdeg(m))
def idempotents(m): return [e for e in ring_elems(m) if pmod(pmul(e, e), m) == e]
idem_data = {}
for N, b in ADM:
    m = cyclotomic_mod2(N); n = odd(N); E = idempotents(m)
    frob_fixes = all(pmod(pmul(e, e), m) == e for e in E)               # a -> a^2: trivially fixes every idempotent
    sig = lambda a: compose_mod(a, ppow_mod(0b10, b % (2 * n) if N % 2 == 0 else b % n, m), m)
    moved = sum(1 for e in E if sig(e) != e)
    prim = [e for e in E if e not in (0, 1) and all(pmod(pmul(e, g), m) in (0, e) for g in E)]
    idem_data[(N, b)] = (len(E), frob_fixes, moved, len(prim), [sig(e) == e for e in prim])
print(f"   Prop 9.9 (idempotents, Frobenius fixes all, moved by the letter, primitive nontrivial, letter fixes each primitive): {idem_data}")
claim("Prop 9.9(a), (b)", "Z_2 (x) Z[zeta_N] has 4 idempotents at 7 and 14 and 2 at 9 and 18; a -> a^2 fixes all of them; every admitted "
      "letter at 7 and 14 moves both primitive idempotents, every admitted letter at 9 and 18 fixes all",
      all(idem_data[(N, b)][0] == 4 and idem_data[(N, b)][1] and idem_data[(N, b)][2] == 2 and idem_data[(N, b)][4] == [False, False]
          for N, b in ADM if N in (7, 14))
      and all(idem_data[(N, b)][0] == 2 and idem_data[(N, b)][1] and idem_data[(N, b)][2] == 0 for N, b in ADM if N in (9, 18)))

# ------------------------------------------------------------------ Prop 9.9(c): the letter's fixed ring modulo 2
fixed_size = {}
for N, b in ADM:
    m = cyclotomic_mod2(N); n = odd(N)
    e = b % n if N % 2 else b % (2 * n)
    img_x = ppow_mod(0b10, e, m)
    fixed = [a for a in ring_elems(m) if compose_mod(a, img_x, m) == a]
    fixed_size[(N, b)] = len(fixed)
claim("Prop 9.9(c)", f"the subring of F_2[x]/Phi_N fixed by the letter has {set(fixed_size.values())} elements at every admitted pair: F_2",
      set(fixed_size.values()) == {2})

# ------------------------------------------------------------------ Prop 9.8: the function-field model, degree of the point 2
degree_data = {}
for N, b in ADM:
    n = odd(N)
    d = next(k for k in range(1, 7) if pow(b, k, n) == 2 % n)
    g = len(fac[N])
    degree_data[(N, b)] = (d, math.gcd(d, 6), g)
print(f"   Prop 9.8 (d = log_b 2 mod 6, gcd(d, 6), places): {degree_data}")
claim("Prop 9.8", "with tau = sigma_b the prime 2 is a point of degree d = log_b 2 mod 6, and gcd(d, 6) equals the number of places "
      "at all eight pairs: d = 2 at (7,3), (14,3); 4 at (7,5), (14,5); 1 at (9,2), (18,11); 5 at (9,5), (18,5)",
      all(v[1] == v[2] for v in degree_data.values())
      and [degree_data[p][0] for p in ADM] == [2, 4, 1, 5, 2, 4, 5, 1])

# ------------------------------------------------------------------ Prop 9.4: is the letter the Frobenius at 2?
letter_kind = {}
for N, b in ADM:
    n = odd(N); u = b % n
    letter_kind[(N, b)] = 'Frobenius' if u == 2 % n else ('inverse' if (u * 2) % n == 1 else
                  ('two letters: Frobenius' if u * u % n == 2 else ('two letters: inverse' if (u * u * 2) % n == 1 else '?')))
print(f"   Prop 9.4: {letter_kind}")
claim("Prop 9.4", "the letter is the Frobenius at 2 at (9, 2) and (18, 11) and its inverse at (9, 5) and (18, 5); at 7 and 14 two "
      "letters are the Frobenius at (7, 3), (14, 3) and its inverse at (7, 5), (14, 5)",
      letter_kind == {(7, 3): 'two letters: Frobenius', (7, 5): 'two letters: inverse', (9, 2): 'Frobenius', (9, 5): 'inverse',
              (14, 3): 'two letters: Frobenius', (14, 5): 'two letters: inverse', (18, 5): 'inverse', (18, 11): 'Frobenius'})

# ------------------------------------------------------------------ Proposition 11.1: binary expansions and carries
def digits(a, n, base, k):
    out, r = [], a
    for _ in range(k): r *= base; out.append(r // n); r %= n
    return out
def carries(a, n, base, k):                                  # the carry of the doubling r -> base*r mod n
    out, r = [], a
    for _ in range(k): out.append((base * r) // n); r = base * r % n
    return out
b7, b9 = digits(1, 7, 2, 6), digits(1, 9, 2, 12)
ident = all(digits(a, n, bs, 30) == carries(a, n, bs, 30) for n in range(2, 60) for a in range(1, n) for bs in (2, 3, 10))
claim("Prop 11.1(d)", f"1/7 = 0.({''.join(map(str, b7[:3]))}) and 1/9 = 0.({''.join(map(str, b9[:6]))}) in base 2; the digits are "
      f"the carries of the doubling at every modulus below 60 and in bases 2, 3, 10 ({ident}): the division algorithm itself",
      b7 == [0, 0, 1] * 2 and b9 == [0, 0, 0, 1, 1, 1] * 2 and ident)
o9 = [pow(2, k, 9) for k in range(6)]
cyc7 = sorted(sorted({u * pow(2, k, 7) % 7 for k in range(3)}) for u in (1, 3))
claim("Prop 11.1(a)", f"mod 9 the doubling is {o9}, its second half the negatives of the first; mod 7 the cycles are {cyc7}; signed, each "
      f"side is +-(1 + 2 + 4) = +-7; as plain residues the sides sum to 7 and 14 (mod 7), 7 and 20 (mod 9)",
      o9 == [1, 2, 4, 8, 7, 5] and o9[3:] == [(-v) % 9 for v in o9[:3]] and cyc7 == [[1, 2, 4], [3, 5, 6]]
      and sum([3, 5, 6]) == 14 and sum([8, 7, 5]) == 20)

# ------------------------------------------------------------------ Proposition 11.1(c): the tick at 7 and the binary places
w7 = [pow(10, k, 7) for k in range(6)]
flips = [w7[k] ^ w7[(k + 1) % 6] for k in range(6)]
side = ['A' if v in (1, 2, 4) else 'B' for v in w7]
gray_mults = [u for u in range(1, 7) if all(bin(v ^ (u * v % 7)).count('1') == 1 for v in range(1, 7))]
claim("Prop 11.1(c)", f"the tick at 7 writes {w7}, sides {side}; places changed {flips}; the multipliers u mod 7 with u*v differing "
      f"from v in one binary place for every v: {gray_mults}",
      w7 == [1, 3, 2, 6, 4, 5] and side == ['A', 'B'] * 3 and flips == [2, 1, 4, 2, 1, 4] and gray_mults == [3, 5])

# ------------------------------------------------------------------ Propositions 9.1, 9.4 and 11.1: small facts
D9 = {pow(2, k, 9) for k in range(6)}; D7 = {pow(2, k, 7) for k in range(3)}
claim("Prop 11.1(a), (b)", "2 = ((1 + sqrt-7)/2)((1 - sqrt-7)/2): (1 + 7)/4 = 2; -1 = 8 = 2^3 lies in <2> mod 9; -1 = 6 does not lie in "
      "<2> = {1, 2, 4} mod 7, which are the squares", (1 + 7) % 4 == 0 and (1 + 7) // 4 == 2 and 8 in D9 and 6 not in D7
      and D7 == {v * v % 7 for v in range(1, 7)})
claim("Props 9.1, 9.4", f"orders: 10 mod 7 = {ordmod(10, 7)}, 10 mod 9 = {ordmod(10, 9)}, 2 mod 9 = {ordmod(2, 9)}, 2 mod 7 = "
      f"{ordmod(2, 7)}; 2 x 5 = {2 * 5 % 9} mod 9", (ordmod(10, 7), ordmod(10, 9), ordmod(2, 9), ordmod(2, 7)) == (6, 1, 6, 3)
      and 2 * 5 % 9 == 1)

# ------------------------------------------------------------------ Proposition 11.1(e): the k search, from k = 1, to 60
def phi_big(n):
    r, m, p = n, n, 2
    while p * p <= m:
        if m % p == 0:
            while m % p == 0: m //= p
            r -= r // p
        p += 1 if p == 2 else 2
    if m > 1: r -= r // m
    return r
def cycles_count(n):                                         # doubling cycles on the units mod n (n odd)
    if n == 1: return 1
    return phi_big(n) // ordmod(2, n)
ks = []
for k in range(1, 41):
    if cycles_count(2 ** k - 1) == 2 and cycles_count(2 ** k + 1) == 1: ks.append(k)
k1 = (cycles_count(1), cycles_count(3))
claim("Prop 11.1(e)", f"k with two doubling cycles mod 2^k - 1 and one mod 2^k + 1, k from 1 to 40: {ks}; at k = 1 the counts are {k1}",
      ks == [3])

# ------------------------------------------------------------------ F1: the forbid's scope over all odd N
rows = []
for n in range(3, 100, 2):
    rows.append((n, cycles_count(n), (n - 1) in {pow(2, k, n) for k in range(ordmod(2, n))}))
above2 = [n for n, c, mir in rows if n > 8 and c >= 2]
below1 = [n for n, c, mir in rows if n < 8 and c == 1]
mirror_moves_above = [n for n, c, mir in rows if n > 8 and not mir]
print(f"   F1: odd N > 8 with two or more doubling cycles: {above2[:12]} ...; odd N < 8 with one cycle: {below1}; "
      f"odd N > 8 where the mirror moves the places: {mirror_moves_above[:12]} ...")
claim("Prop 11.2", "read over all odd levels, 'a level above the octave whose binary has two cycles' and 'a level below it with one "
      "cycle' both occur (17, 23, 31, ...; 3, 5): the forbid holds only for the admitted levels, where it is a finite computation",
      17 in above2 and 23 in above2 and below1 == [3, 5] and 23 in mirror_moves_above)

print(f"\n{sum(OUT)} of {len(OUT)} claims hold, {time.time() - T0:.1f} s")
sys.exit(0 if all(OUT) else 1)
