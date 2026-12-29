"""Products of the gamma_t over every subgroup of the group of classes.

For an odd prime p the classes are (Z/p)^x / {+1,-1}, a cyclic group of order n = (p-1)/2; f is the least
f >= 1 with 2^f = +-1 (mod p) and g = n/f.  gamma_t = z^t + z^(-t) in A_p = F_2[z]/(Phi_p(z)).
For every divisor k of n let H_k be the subgroup of index k.  The program computes, exactly,
P_k = prod_{t in H_k} gamma_t.  The arithmetic is in F_2[z]/(z^p - 1): a polynomial is a Python integer whose
bit i is the coefficient of z^i, and multiplication by gamma_t is the XOR of two cyclic rotations.  A product of
gamma_t has augmentation 0, and it is 1 in A_p exactly when it equals z + z^2 + ... + z^(p-1) in
F_2[z]/(z^p - 1) (it is then 1 + Phi_p).

H_k is an orbit of t -> 2^e t exactly when k = e*g with e | f (a single relative norm N_e).  H_k contains 2
exactly when k | g, and then P_k = 1 for a trivial reason (a union of orbits of doubling).
Printed for each prime with a nontrivial event: every k with P_k = 1 and k not dividing g; e_max; and a line
CERTIFICATE when some k has P_k = 1 and n/k < f/e_max, which shows that l(p) is not attained by a single
relative norm at p.
Usage: python3 -B this.py LOW HIGH
"""
import sys

def primes_upto(b):
    s = bytearray([1]) * (b + 1); s[0:2] = b"\x00\x00"
    for i in range(2, int(b ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(b + 1) if s[i]]

def primitive_root(p):
    m = p - 1; fac = []; q = 2
    while q * q <= m:
        if m % q == 0:
            fac.append(q)
            while m % q == 0: m //= q
        q += 1
    if m > 1: fac.append(m)
    for r in range(2, p):
        if all(pow(r, (p - 1) // q, p) != 1 for q in fac):
            return r

def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]

def subgroup_product(p, classes):
    """prod over the given residues t of (z^t + z^(p-t)) in F_2[z]/(z^p - 1)."""
    mask = (1 << p) - 1
    a = 1
    for t in classes:
        u = p - t
        a = (((a << t) | (a >> u)) ^ ((a << u) | (a >> t))) & mask
    return a

def main(lo, hi):
    ncert = 0
    for p in primes_upto(hi):
        if p < 3 or p < lo: continue
        n = (p - 1) // 2
        f = 1
        while pow(2, f, p) not in (1, p - 1): f += 1
        g = n // f
        rho = primitive_root(p)
        ONE = ((1 << p) - 1) ^ 1
        hits = []            # indices k with product 1
        for k in divisors(n):
            H = [pow(rho, k * i, p) for i in range(n // k)]
            # H_k as residues; rho^n = -1 so these are distinct classes
            assert len({min(t, p - t) for t in H}) == n // k
            if subgroup_product(p, H) == ONE:
                hits.append(k)
        for k in divisors(g):
            assert k in hits, (p, k)          # unions of orbits of doubling
        single = [k // g for k in hits if k % g == 0]      # the e with N_e(gamma_1) = 1
        e_max = max(single)
        nontrivial = [k for k in hits if g % k != 0]
        if nontrivial:
            best = min(n // k for k in nontrivial)
            cert = best < f // e_max
            ncert += cert
            print("p=%d f=%d g=%d e_max=%d shortest_single_norm=%d nontrivial_subgroups(index:size:single_norm_e)=%s%s" % (
                p, f, g, e_max, f // e_max,
                ",".join("%d:%d:%s" % (k, n // k, (k // g) if k % g == 0 else "-") for k in nontrivial),
                "  CERTIFICATE size %d < %d" % (best, f // e_max) if cert else ""))
            sys.stdout.flush()
    print("range %d..%d done; certificates: %d" % (lo, hi, ncert))

if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]))
