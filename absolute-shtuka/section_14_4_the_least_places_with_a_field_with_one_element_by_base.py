"""The least number of places at which the register has a field with one element, in the bases 2 to 12.

In base b the register of n places is the ring of integers modulo b^n - 1 (Definition 14.4g, stated for base ten). A field
with one element in it (Definition 14.4h) is a factor Z/p, for a prime p that divides b^n - 1 exactly once, on whose
non-zero elements multiplication by b has one orbit; that is, b has order p - 1 modulo p. Then p - 1 divides n, so that p
is at most n + 1. Checked, in exact integers:

- Remark 14.4k: for each base from 2 to 12, the least n up to 60 and its primes, compared with the values that the remark
  states; in the square bases 4 and 9 none is found up to 60 places, and the paper states that there is none.
- Theorem 14.4j, as the entry for base ten: the least number of places is six, and 7 is the only prime there, the field
  of the sevenths of Theorem 14.4i.
- Remark 14.4l: at eighteen places both 7 and 19 give such a field.

The program ends with an assertion error when a value differs.
"""
def order(b, p):
    k, x = 1, b % p
    while x != 1: x = (x * b) % p; k += 1
    return k
isprime = lambda n: n > 1 and all(n % d for d in range(2, int(n**0.5) + 1))
found = {}
for b in range(2, 13):
    found[b] = None
    for n in range(1, 61):
        m = b**n - 1
        ps = [p for p in range(2, n + 2) if isprime(p) and n % (p - 1) == 0 and m % p == 0 and m % (p * p) != 0 and b % p != 0 and order(b, p) == p - 1]
        if ps: found[b] = (n, ps); break
print(found)
want = {2: (2, [3]), 3: (1, [2]), 4: None, 5: (2, [3]), 6: (10, [11]), 7: (1, [2]), 8: (4, [5]), 9: None, 10: (6, [7]), 11: (1, [2]), 12: (4, [5])}
assert found == want, "differs from Remark 14.4k"
R18 = 10**18 - 1
assert all(R18 % p == 0 and R18 % (p * p) != 0 and order(10, p) == p - 1 for p in (7, 19))
print("agrees with the sentence of Remark 14.4k; at eighteen places both 7 and 19 give such a field")
