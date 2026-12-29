"""27 December 2026. The exact order of gamma_1 at 821, and primality of the factors.

The factor lists of 2^410 - 1 and 2^175 - 1 are those printed by the earlier factorization; here they are only
candidates: their product is compared with 2^f - 1, and each is proved prime: below 2^64 by sympy.isprime
(deterministic there), above by a Lucas certificate built here: q - 1 factored by sympy.factorint, each factor
proved prime recursively, and a witness a with a^(q-1) = 1 and a^((q-1)/r) != 1 for every prime r | q - 1.
Then at 821: gamma_1^(M/l) for each prime l | M (M squarefree checked), so the index of <gamma_1> is the product
of the l with gamma_1^(M/l) = 1; and the binary weights of k*M/index.
"""
from sympy import isprime, factorint
def clmul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        a <<= 1; b >>= 1
    return r
def pmod(a, m):
    dm = m.bit_length() - 1
    while a.bit_length() - 1 >= dm:
        a ^= m << (a.bit_length() - 1 - dm)
    return a
def pow_A(x, E, p):
    m = (1 << p) - 1; r = 1
    while E:
        if E & 1: r = pmod(clmul(r, x), m)
        x = pmod(clmul(x, x), m); E >>= 1
    return r
def lucas(q, log, depth=0):
    if q < 2 ** 64:
        return isprime(q)
    fac = factorint(q - 1)
    ok = all(lucas(r, log, depth + 1) for r in fac)
    for a in range(2, 1000):
        if pow(a, q - 1, q) == 1 and all(pow(a, (q - 1) // r, q) != 1 for r in fac):
            log.append(("  " * depth) + f"{q}: witness {a}; q-1 = " + " * ".join(f"{r}^{e}" if e > 1 else str(r) for r, e in sorted(fac.items())))
            return ok
    return False

F410 = [3, 11, 31, 83, 13367, 2940521, 164511353, 8831418697, 70171342151,
        3655725065508797181674078959681, 2125820563389437533390243893834597846757304863651]
F175 = [31, 71, 127, 601, 1801, 39551, 122921, 60816001, 535347624791488552837151]
for f, F in ((410, F410), (175, F175)):
    prod = 1
    for q in F: prod *= q
    print(f"2^{f} - 1 equals the product: {prod == 2 ** f - 1}; distinct factors: {len(set(F)) == len(F)}")
    for q in F:
        log = []
        ok = lucas(q, log)
        print(f"  {q}: prime {ok}" + (" (below 2^64, deterministic)" if q < 2 ** 64 else " (Lucas certificate)"))
        for line in log: print("    " + line)

p = 821; M = 2 ** 410 - 1
g1 = (1 << 1) ^ (1 << (p - 1))
index = 1
for l in F410:
    one = pow_A(g1, M // l, p) == 1
    print(f"821: gamma_1^(M/{l}) = 1: {one}")
    if one: index *= l
print("821: index of <gamma_1> =", index)
d = M // index
ws = [bin(k * d).count("1") for k in range(1, index + 1)]
print("821: binary weights of k*M/index, k = 1..index:", ws)
print("821: l(821) = min =", min(ws))
