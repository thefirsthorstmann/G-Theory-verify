"""The three further primes of Proposition 13.4.45e(b), second arithmetic (sets of exponents).

1381 (f = 690, g = 1) and 1607 (f = 803, g = 1): the classes are +-2^i; for the prime l (151, 23) the sets of
digits of k*M/l, 0 < k < l, are formed, the least number of digits is found, and the product over one such set
is shown to be 1.  1297 (f = 324, g = 2): the classes 2^i with i = 0 or 1 modulo 4 (the digits of M/5).
At each prime the orbits of t -> 2^q t, q a prime divisor of f, are shown not to be relations (so e_max = 1).
"""
def product_is_one_sets(p, classes):
    a = {0}
    for t in classes:
        a = {(x + t) % p for x in a} ^ {(x - t) % p for x in a}
    return a == set(range(1, p))
def prime_divisors(m):
    out = []; q = 2
    while q * q <= m:
        if m % q == 0:
            out.append(q)
            while m % q == 0: m //= q
        q += 1
    if m > 1: out.append(m)
    return out
allok = True
for p, l, expect in ((1297, 5, 162), (1381, 151, 230), (1607, 23, 292)):
    n = (p - 1) // 2; f = 1
    while pow(2, f, p) not in (1, p - 1): f += 1
    g = n // f; M = 2 ** f - 1
    cls = lambda t: min(t % p, p - t % p)
    assert M % l == 0
    wts = sorted((bin(k * (M // l)).count("1"), k) for k in range(1, l))
    wt, k = wts[0]
    v = k * (M // l)
    S = sorted({cls(pow(2, i, p)) for i in range(f) if (v >> i) & 1})
    rel = len(S) == wt and product_is_one_sets(p, S)
    norms = [(q, product_is_one_sets(p, sorted({cls(pow(2, q * j, p)) for j in range(f // q)}))) for q in prime_divisors(f)]
    good = rel and wt == expect and all(not r for _, r in norms) and wt < f
    allok &= good
    print("p=%d f=%d g=%d l=%d: least digits of k*M/l is %d (k=%d; all values %s); the %d classes have product 1: %s; "
          "N_q(gamma_1) = 1 for q | f: %s; %s" % (p, f, g, l, wt, k, sorted(set(w for w, _ in wts)), len(S), rel, norms,
                                                    "PASS" if good else "FAIL"), flush=True)
print("RESULT:", "PASS" if allok else "FAIL")
