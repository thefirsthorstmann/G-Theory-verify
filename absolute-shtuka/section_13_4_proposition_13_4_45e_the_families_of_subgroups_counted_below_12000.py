"""How many primes below 12000 lie in each family of subgroups that can give a relation
shorter than every single relative norm, against the number at which it does (read from the outputs of section_13_4_propositions_13_4_45c_and_13_4_45e_the_products_over_the_subgroups_of_the_classes).

A subgroup H of index k with k > g and g not dividing k.  The order of 2 modulo H is e' = k / gcd(k, g); the
product over H is fixed by H and by t -> 2^(e') t, so it lies in a product of k/e' fields with 2^(e') elements.
Under an even spread of that value the product is 1 with frequency (2^(e') - 1)^(-(k/e')).  This is a model for
comparison, not a statement about the primes.
Also checked: the factorisation of 2^175 - 1 used at 1051 multiplies back.
"""
import glob, os, re
from fractions import Fraction
here = os.path.dirname(os.path.abspath(__file__))

def primes_upto(b):
    s = bytearray([1]) * (b + 1); s[0:2] = b"\x00\x00"
    for i in range(2, int(b ** 0.5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(b + 1) if s[i]]
def gcd(a, b):
    while b: a, b = b, a % b
    return a

cert = {}
for fn in sorted(glob.glob(os.path.join(here, "outputs", "section_13_4_propositions_13_4_45c_and_13_4_45e_the_products_over_the_subgroups_of_the_classes.*.out.txt"))):
    for line in open(fn):
        m = re.match(r"p=(\d+) f=(\d+) g=(\d+) e_max=(\d+) .*=(\S+)\s+CERTIFICATE size (\d+) < (\d+)", line)
        if m:
            p = int(m.group(1)); subs = [tuple(x.split(":")) for x in m.group(5).split(",")]
            k = [int(a) for a, b, c in subs if int(b) == int(m.group(6))][0]
            cert[p] = (int(m.group(2)), int(m.group(3)), k)
print("certificates read from the outputs of section_13_4_propositions_13_4_45c_and_13_4_45e_the_products_over_the_subgroups_of_the_classes:", sorted(cert.items()))
fam = {}
for p in primes_upto(12000):
    if p < 3: continue
    n = (p - 1) // 2; f = 1
    while pow(2, f, p) not in (1, p - 1): f += 1
    g = n // f
    for k in range(1, n + 1):
        if n % k == 0 and k > g and g % k != 0 and k % g != 0:
            e1 = k // gcd(k, g)
            if e1 <= 6 and k // e1 <= 2:               # only the families with a frequency above 1/4000
                fam.setdefault((g, k), []).append(p)
print("\nfamily (g, index k): number of primes below 12000, expected number under the even spread, primes with a relation")
tot_e = Fraction(0); tot_h = 0
for (g, k) in sorted(fam):
    e1 = k // gcd(k, g); freq = Fraction(1, (2 ** e1 - 1) ** (k // e1))
    hit = [p for p in fam[(g, k)] if p in cert and cert[p][2] == k]
    tot_e += freq * len(fam[(g, k)]); tot_h += len(hit)
    if len(fam[(g, k)]) * freq > Fraction(1, 4) or hit:
        print("  g=%d k=%d e'=%d: %d primes, expected %.2f, found %d %s" % (g, k, e1, len(fam[(g, k)]), float(freq * len(fam[(g, k)])), len(hit), hit))
print("all listed families together: expected %.2f, found %d" % (float(tot_e), tot_h))
print("least prime in the family g=2, k=3:", min(fam[(2, 3)]), "; first ten:", fam[(2, 3)][:10])
M = 31 * 71 * 127 * 601 * 1801 * 39551 * 122921 * 60816001 * 535347624791488552837151
print("\n31*71*127*601*1801*39551*122921*60816001*535347624791488552837151 == 2^175 - 1:", M == 2 ** 175 - 1)
