"""27 December 2026. Whether the prime factors above 2^64 of 2^f - 1 at the sixteen primes
701 to 811 (the first programs section_13_4_proposition_13_4_45e_the_whole_module_of_relations_at_the_sixteen_primes_from_701_to_811, section_13_4_proposition_13_4_45e_at_719_gamma_1_generates_the_multiplicative_group: Baillie-PSW only) can be proved prime by Lucas certificates.

Usage: python3 -B this.py             every prime p, each factor in its own process with a limit (subprocess)
       python3 -B this.py --fac p     print the factors of 2^f - 1 above 2^64 (sympy.factorint on Phi_d(2), d | f;
                                     at 719 the trial-division factors and the two candidates of section_13_4_proposition_13_4_45e_at_719_gamma_1_generates_the_multiplicative_group are used,
                                     each checked by exact division, and the cofactor)
       python3 -B this.py --cert q    a recursive Lucas certificate for q (factors of q - 1 by sympy.factorint;
                                     below 2^64 sympy.isprime, deterministic there)
The product of the factors is checked against 2^f - 1 in --fac.
"""
import sys, subprocess
def f_of(p):
    k, x = 1, 2 % p
    while x not in (1, p - 1): x = x * 2 % p; k += 1
    return k
def fac(p):
    from sympy import factorint, cyclotomic_poly, isprime
    f = f_of(p); M = 2 ** f - 1; F = {}
    if p == 719:
        C = M; l = 719
        while l < 4 * 10 ** 9:
            if pow(2, f, l) == 1:
                while C % l == 0: F[l] = F.get(l, 0) + 1; C //= l
            l += 718
        for c in (65877330027880703, 370906580744492785430299503112990447):
            assert C % c == 0; F[c] = 1; C //= c
        F[C] = 1
    else:
        for d in [d for d in range(1, f + 1) if f % d == 0]:
            for q, e in factorint(int(cyclotomic_poly(d, 2))).items():
                F[q] = F.get(q, 0) + e
    prod = 1
    for q, e in F.items(): prod *= q ** e
    assert prod == M
    return [q for q in F if q >= 2 ** 64]
def cert(q, depth=0, log=None):
    from sympy import factorint, isprime
    if q < 2 ** 64: return isprime(q)
    fa = factorint(q - 1)
    if not all(cert(r, depth + 1, log) for r in fa): return False
    for a in range(2, 2000):
        if pow(a, q - 1, q) == 1 and all(pow(a, (q - 1) // r, q) != 1 for r in fa):
            log.append("  " * depth + f"{q} witness {a}"); return True
    return False
if __name__ == "__main__":
    if sys.argv[1:2] == ["--fac"]:
        print(" ".join(map(str, fac(int(sys.argv[2]))))); sys.exit(0)
    if sys.argv[1:2] == ["--cert"]:
        log = []; ok = cert(int(sys.argv[2]), 0, log); print(ok); print("\n".join(log)); sys.exit(0)
    PR = [q for q in range(701, 812) if all(q % d for d in range(2, int(q ** 0.5) + 1))]
    for p in PR:
        try:
            r = subprocess.run([sys.executable, "-B", sys.argv[0], "--fac", str(p)], capture_output=True, text=True, timeout=400)
            big = [int(x) for x in r.stdout.split()]
        except subprocess.TimeoutExpired:
            print(f"p = {p}: factorisation not completed in 400 s", flush=True); continue
        if r.returncode != 0:
            print(f"p = {p}: factorisation failed: {r.stderr[-300:]}", flush=True); continue
        for q in big:
            try:
                c = subprocess.run([sys.executable, "-B", sys.argv[0], "--cert", str(q)], capture_output=True, text=True, timeout=600)
                res = c.stdout.split("\n")[0]
            except subprocess.TimeoutExpired:
                res = "NOT CERTIFIED in 600 s"
            print(f"p = {p}: factor {q} ({len(str(q))} digits): Lucas certificate {res}", flush=True)
        if not big: print(f"p = {p}: no factor above 2^64", flush=True)
