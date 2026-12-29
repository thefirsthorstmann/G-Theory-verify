"""The sevenths are a field with one element in the register of six decimal places.

The register of n places is the ring of integers modulo 10^n - 1, and multiplication by 10, the shift, moves each digit
one place to the left and returns the first digit to the last place (Definition 14.4g). A field with one element in the
register is a direct factor that is a field and on whose non-zero elements the shift has a single orbit (Definition
14.4h). Checked, in exact integers:

- Theorem 14.4i(i) to (iii): 142857 is its own square in the register of six places; its seven multiples are closed under
  addition and multiplication, with unit 142857 and an inverse for each non-zero element, and k -> k e respects both
  operations for all 49 pairs; the six non-zero elements are the six rotations of the string 142857, each once; the shift
  is multiplication by 428571, whose six powers are the six non-zero elements, as clause (v) uses.
- Theorem 14.4i(iv): the three multiples of 333333 are closed under addition, and their products with one another and with
  the multiples of 142857 are zero.
- Theorem 14.4j, by a survey: at one to eight places, the primes that divide 10^n - 1 exactly once, each with the number
  of orbits of the shift on its non-zero elements. No factor has a single orbit at one to five places, and at six places
  the prime 7 alone has.
- Remark 14.4l: the 116 primes below 2000 at which 10 has order p - 1; the string of 1/p is itself the unit at 7 alone,
  and the square of the prime divides 10^(p - 1) - 1 at 487 alone; the units at 17 and 19. The sum of 1/p over these
  primes, the number expected by chance, is computed in floating point and printed.

Remark 14.4k, on the other bases, is checked by section_14_4_the_least_places_with_a_field_with_one_element_by_base.py.
The program prints its results; it asserts nothing.
"""
R = 10**6 - 1; e = R // 7; s = lambda n, w=6: "%0*d" % (w, n); rot = lambda t, j: t[j:] + t[:j]
print("e =", e, "| e*e =", e * e, "| e*e mod (10^6 - 1) == e:", (e * e) % R == e, "| split at six places:", (e * e) // 10**6, "+", (e * e) % 10**6, "=", (e * e) // 10**6 + (e * e) % 10**6)
F = [(k * e) % R for k in range(7)]
print("elements:", [s(x) for x in F])
print("closed under + and x:", all((a + b) % R in F and (a * b) % R in F for a in F for b in F),
      "| k e + j e = (k+j) e and k e x j e = (kj) e, numerators modulo 7:", all((F[a] + F[b]) % R == F[(a + b) % 7] and (F[a] * F[b]) % R == F[(a * b) % 7] for a in range(7) for b in range(7)))
print("unit is e:", all((e * x) % R == x for x in F), "| inverses:", {k: next(j for j in range(1, 7) if (F[k] * F[j]) % R == e) for k in range(1, 7)})
print("the six non-zero elements are the six rotations of 142857, each once:", sorted(s(x) for x in F[1:]) == sorted(rot(s(e), j) for j in range(6)))
print("rotation by one place is multiplication by", s(F[3]), ":", all(s((F[3] * x) % R) == rot(s(x), 1) for x in F[1:]), "| its powers:", [s(pow(F[3], j, R)) for j in range(1, 7)])
t = R // 3
print("thirds:", [s((k * t) % R) for k in range(3)], "| closed under +:", all(((a + b) * t) % R in [(k * t) % R for k in range(3)] for a in range(3) for b in range(3)), "| third x third:", sorted({(a * t * b * t) % R for a in range(3) for b in range(3)}), "| seventh x third:", sorted({(x * k * t) % R for x in F for k in range(3)}))
print("one place, modulo 9: 3 x 3 =", (3 * 3) % 9, "| 3 x 6 =", (3 * 6) % 9, "| 6 x 6 =", (6 * 6) % 9)
def factor(n):
    f, d = {}, 2
    while d * d <= n:
        while n % d == 0: f[d] = f.get(d, 0) + 1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n, 0) + 1
    return f
def order(b, p):
    k, x = 1, b % p
    while x != 1: x = (x * b) % p; k += 1
    return k
for n in range(1, 9):
    f = factor(10**n - 1)
    print("places %d: 10^n - 1 = %s | field factors (prime: orbits of the shift on its non-zero elements): %s" % (n, f, {p: (p - 1) // order(10, p) for p, a in f.items() if a == 1}))
isprime = lambda n: n > 1 and all(n % d for d in range(2, int(n**0.5) + 1))
full = [p for p in range(7, 2000) if isprime(p) and p not in (2, 5) and order(10, p) == p - 1]
print("primes below 2000 where ten runs through every unit: %d, the first eight %s" % (len(full), full[:8]))
print("  among them, the string of 1/p is itself the unit ((10^(p-1) - 1)/p = 1 modulo p):", [p for p in full if pow(10, p - 1, p * p) == 1 + p], "| no field in the register (p squared divides 10^(p-1) - 1):", [p for p in full if pow(10, p - 1, p * p) == 1])
print("  sum of 1/p over them (the number expected by chance): %.3f" % sum(1.0 / p for p in full))
for p in (17, 19):
    Rp = 10**(p - 1) - 1; c = Rp // p; u = (pow(c % p, -1, p) * c) % Rp
    print("  p = %d: unit %s = %d x the string of 1/p; a rotation of it: %s; its own square: %s" % (p, s(u, p - 1), pow(c % p, -1, p), s(u, p - 1) in [rot(s(c, p - 1), j) for j in range(p - 1)], (u * u) % Rp == u))
