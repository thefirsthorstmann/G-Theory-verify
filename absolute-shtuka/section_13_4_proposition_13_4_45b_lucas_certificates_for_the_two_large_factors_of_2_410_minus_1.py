"""Lucas certificates for the two prime factors of 2^410 - 1 above 2^64,
3655725065508797181674078959681 (a factor of Phi_205(2)) and
2125820563389437533390243893834597846757304863651 = Phi_410(2).
For each q: the complete factorisation of q - 1 (sympy.factorint), a base a with a^(q-1) = 1 and
a^((q-1)/r) != 1 (mod q) for every prime r | q - 1, and the same recursively for the prime factors above 10^6
(below 10^6: trial division).  The factorisation of q - 1 may not finish in the time allowed; the lines are
flushed as they are found.
"""
from sympy import factorint
def trial_prime(m):
    if m < 2: return False
    i = 2
    while i * i <= m:
        if m % i == 0: return False
        i += 1
    return True
def certificate(q, depth=0):
    pad = "   " * depth
    if q < 10 ** 6:
        ok = trial_prime(q); print("%s%d: prime by trial division: %s" % (pad, q, ok), flush=True); return ok
    fac = factorint(q - 1)
    prod = 1
    for r, a in fac.items(): prod *= r ** a
    assert prod == q - 1
    print("%s%d - 1 = %s" % (pad, q, " * ".join("%d^%d" % (r, a) if a > 1 else str(r) for r, a in sorted(fac.items()))), flush=True)
    if not all(certificate(r, depth + 1) for r in sorted(fac)): return False
    for a in range(2, 1000):
        if pow(a, q - 1, q) == 1 and all(pow(a, (q - 1) // r, q) != 1 for r in fac):
            print("%sbase %d: a^(q-1) = 1 and a^((q-1)/r) != 1 for every prime r | q - 1: %d is prime" % (pad, a, q), flush=True)
            return True
    return False
for q in (3655725065508797181674078959681, 2125820563389437533390243893834597846757304863651):
    print("CERTIFICATE for %d: %s" % (q, certificate(q)), flush=True)
