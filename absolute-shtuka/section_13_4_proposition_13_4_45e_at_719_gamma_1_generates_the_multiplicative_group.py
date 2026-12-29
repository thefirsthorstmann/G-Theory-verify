"""p = 719, f = 359 (prime), g = 1, M = 2^359 - 1.  By Proposition 13.4.45d(iii), l(719) is
attained by a single relative norm exactly when gamma_1 generates the multiplicative group of the field with
2^359 elements, that is, when gamma_1^(M/l) != 1 for every prime l dividing M.

Step 1: the prime factors l = 718 k + 1 of M below 4*10^9, by trial division (every prime factor of M is of
        this form, since 2 has order 359 modulo it).
Step 2: two further candidate factors, written here from memory of the published tables of factors of 2^n - 1
        (nothing was downloaded); each is only used if it divides M exactly, which the program checks.
Step 3: the cofactor; whether it is prime (sympy.isprime: Baillie-PSW above 2^64).  If it is composite the
        factorisation is not complete and the question at 719 is NOT DECIDED by this program.
Step 4: gamma_1^(M/l) for every prime factor l found, with cyclic rotations of bit vectors modulo z^p - 1.
"""
from sympy import isprime
p = 719; f = 359; M = 2 ** f - 1
assert all(pow(2, j, p) not in (1, p - 1) for j in range(1, f)) and pow(2, f, p) in (1, p - 1)
MASK = (1 << p) - 1; ONE = MASK ^ 1
def rot(a, t):
    t %= p
    return ((a << t) | (a >> (p - t))) & MASK if t else a
def mul(a, b):
    out = 0; i = 0
    while b:
        if b & 1: out ^= rot(a, i)
        b >>= 1; i += 1
    return out
def subst(a, s):
    out = 0; i = 0
    while a:
        if a & 1: out |= 1 << (i * s % p)
        a >>= 1; i += 1
    return out
def power(a, e):
    result = None; k = 0
    while e:
        if e & 1:
            t = subst(a, pow(2, k, p)); result = t if result is None else mul(result, t)
        e >>= 1; k += 1
    return result
g1 = (1 << 1) | (1 << (p - 1))
assert power(g1, M) == ONE                                   # control: gamma_1^M = 1
found = []; C = M
l = 719
while l < 4 * 10 ** 9:
    if pow(2, f, l) == 1:
        while C % l == 0: found.append(l); C //= l
    l += 718
print("step 1: factors 718k + 1 below 4*10^9:", found, flush=True)
for cand in (65877330027880703, 370906580744492785430299503112990447):
    if C % cand == 0:
        found.append(cand); C //= cand
        print("step 2: the candidate %d divides M" % cand, flush=True)
    else:
        print("step 2: the candidate %d does NOT divide the cofactor; not used" % cand, flush=True)
print("step 3: cofactor with %d digits: %d" % (len(str(C)), C), flush=True)
prod = C
for l in found: prod *= l
assert prod == M
cp = isprime(C)
print("step 3: the factors found are prime: %s; the cofactor is prime (Baillie-PSW): %s" % ([isprime(l) for l in found], cp), flush=True)
tests = [(l, power(g1, M // l) == ONE) for l in found + ([C] if cp else [])]
print("step 4: gamma_1^(M/l) = 1 for l in the factors%s: %s" % (" and the cofactor" if cp else "", [(str(l)[:12] + ("..." if len(str(l)) > 12 else ""), r) for l, r in tests]), flush=True)
if any(r for _, r in tests):
    print("RESULT: gamma_1 is an l-th power for some l: l(719) < 359, NOT ATTAINED by a single relative norm")
elif cp and len(set(found)) == len(found):
    print("RESULT: the factorisation is complete and squarefree, gamma_1 generates the multiplicative group, R = 0, l(719) = 359 = f/e_max: ATTAINED")
else:
    print("RESULT: NOT DECIDED (the cofactor is composite and not factored)")
