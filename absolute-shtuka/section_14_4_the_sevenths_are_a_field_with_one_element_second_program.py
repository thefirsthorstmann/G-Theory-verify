"""The sevenths as a field with one element in the decimal register, by a second program.

The program uses sympy for factorizations, primes and orders and shares no function with
section_14_4_the_sevenths_are_a_field_with_one_element_in_the_register_of_six_places.py. Checked, in exact integers:

- Theorem 14.4i, in the register and with the shift of Definition 14.4g: 142857 is its own square; its seven multiples are
  a ring isomorphic to Z/7, on all 49 pairs; the shift is the rotation of the digits and multiplication by 428571, with
  one orbit on the six non-zero elements; the multiples of 333333 have zero products; and 142857 is 1 modulo 7 and 0
  modulo 142857, so that the field is a direct factor of the register.
- Theorem 14.4j, for the fields of Definition 14.4h: the prime factors that divide 10^n - 1 exactly once, with the orbits
  of the shift, at one to twelve places; and at one to six places a search over every idempotent of the register, which
  finds the field of the sevenths at six places and no other.
- Remark 14.4k: the least number of places in each base from 2 to 12, in a search up to 39 places; for the square bases 4
  and 9, that no odd prime below 1000 has order p - 1 and that 2 never divides the modulus exactly once up to 40 places.
- Remark 14.4l: of the 116 primes below 2000 at which 10 has order p - 1, the 115 whose square does not divide
  10^(p - 1) - 1, the unit at each, and the multiples at 487, whose products are zero; the primes that give a field with one
  element at sixteen (17), eighteen (7 and 19) and twenty-two places (23).

The program prints its results; it asserts only that each unit of Remark 14.4l is its own square.
"""
from sympy import factorint, primerange, n_order

def rot(s, j): return s[j:] + s[:j]

print("== Theorem 14.4i ==")
M = 10**6 - 1; e = 142857
print("7e == M:", 7*e == M, " e mod 7:", e % 7, " e = 7*20408+1:", e == 7*20408+1)
print("e*e =", e*e, " e*e mod M =", e*e % M, " (i):", e*e % M == e)
F = [k*e % M for k in range(7)]
print("F:", F, " distinct:", len(set(F)) == 7)
ok_add = all((a+b) % M in F for a in F for b in F); ok_mul = all(a*b % M in F for a in F for b in F)
hom = all((k*e)*(j*e) % M == (k*j % 7)*e % M and (k*e+j*e) % M == ((k+j) % 7)*e % M for k in range(7) for j in range(7))
print("closed +:", ok_add, " closed *:", ok_mul, " k->ke ring hom Z/7->F, 49 pairs:", hom)
print("unit e acts as identity on F:", all(e*x % M == x for x in F))
print("ideal (multiples of e mod M) equals F:", sorted({x*e % M for x in range(M+1) if x < 50}) == sorted(F))
print("10e mod M == 3e:", 10*e % M == 3*e % M, " 3e =", 3*e)
pw = [pow(3*e, j, M) for j in range(1, 7)]
print("powers of 3e:", pw)
strs = ["%06d" % x for x in F[1:]]
rots = {rot("142857", j) for j in range(6)}
print("non-zero F strings == rotations of 142857:", set(strs) == rots, " 6 distinct rotations:", len(rots) == 6)
print("shift(x)=10x mod M is digit rotation on all F:", all("%06d" % (10*x % M) == rot("%06d" % x, 1) for x in F[1:]))
print("orbit of e under shift:", [10**j*e % M for j in range(6)])
th = [0, 333333, 666666]
print("thirds closed +:", all((a+b) % M in th for a in th for b in th),
      " products zero:", all(a*b % M == 0 for a in th for b in th), " with F zero:", all(a*x % M == 0 for a in th for x in F))
print("333333 == 7*47619:", 333333 == 7*47619, " 333333^2 == 111111*M:", 333333**2 == 111111*M)
print("factor 999999:", factorint(M))
print("idempotent at 7 via CRT: e = 1 mod 7, 0 mod 142857:", e % 7 == 1 and e % 142857 == 0, " gcd(7,142857)=1:", 142857 % 7 != 0)

print("== Theorem 14.4j (base 10, n = 1..12): field direct factors Z/p (p || 10^n-1), orbits = (p-1)/ord ==")
def field_factors(b, n):
    m = b**n - 1
    if m <= 1: return []
    out = []
    for p, a in factorint(m).items():
        if a == 1:
            o = n_order(b % p, p) if b % p else None
            out.append((p, (p-1)//o if o else None))
    return sorted(out)
for n in range(1, 13):
    ff = field_factors(10, n)
    print(n, ff, " one-orbit:", [p for p, k in ff if k == 1])

print("== brute force small n: idempotents of Z/(10^n-1) whose ideal is a field with one shift orbit ==")
for n in range(1, 7):
    m = 10**n - 1; hits = []
    for u in range(1, m):
        if u*u % m != u: continue
        ideal = sorted({k*u % m for k in range(m // __import__('math').gcd(u, m) + 1)})
        q = len(ideal)
        # field test: ring eR with unit u, of prime order with every nonzero invertible
        if q < 2: continue
        isfield = all(any(x*y % m == u for y in ideal) for x in ideal if x)
        if not isfield: continue
        orb = set(); x = u
        for _ in range(q + 1): orb.add(x); x = 10*x % m
        if len(orb) == q - 1: hits.append((u, q))
    print(n, "one-orbit field factors (unit, size):", hits)

print("== Remark 14.4l ==")
cnt = 0; unit_is_c = []; sq = []; notes = {}
for p in primerange(3, 2000):
    if p == 5: continue
    if n_order(10, p) != p - 1: continue
    m = 10**(p-1) - 1; c = m // p
    if m % (p*p) == 0: sq.append(p); continue
    cnt += 1
    k = pow(c, -1, p); u = k*c % m
    assert u*u % m == u
    if k == 1: unit_is_c.append(p)
    if p in (7, 17, 19):
        s = str(c).zfill(p-1); us = str(u).zfill(p-1)
        notes[p] = (k, any(rot(s, j) == us for j in range(p-1)))
print("primes <2000, full period, p^2 not dividing:", cnt, " unit == c at:", unit_is_c, " p^2 divides at:", sq)
print("k and 'unit is a rotation of c' at 7,17,19:", notes)
m = 10**486 - 1; c = m // 487
print("487: c*c mod M == 0:", c*c % m == 0)
print("other one-orbit fields in the register of p-1 places, p=19:", [p for p, k in field_factors(10, 18) if k == 1])
print("p=17:", [p for p, k in field_factors(10, 16) if k == 1], " p=23:", [p for p, k in field_factors(10, 22) if k == 1])

print("== by base, least n with a one-orbit field factor ==")
for b in range(2, 13):
    for n in range(1, 40):
        ff = [p for p, k in field_factors(b, n) if k == 1]
        if ff: print("base", b, "least n", n, "primes", ff); break

print("== addendum: counts and the squares bases ==")
fp = [p for p in primerange(3, 2000) if p != 5 and n_order(10, p) == p - 1]
print("full-period primes below 2000:", len(fp), " 487 among them:", 487 in fp)
for b in (4, 9):
    print("base", b, "any odd p with ord_p(b) = p-1 below 1000:", [p for p in primerange(3, 1000) if b % p and n_order(b, p) == p-1],
          " 2 divides b^n-1 exactly once for some n<=40:", any((b**n-1) % 2 == 0 and (b**n-1) % 4 != 0 for n in range(1, 41)))
print("base 2, n=1: 2^1-1 =", 2**1-1, "(the zero ring)")
