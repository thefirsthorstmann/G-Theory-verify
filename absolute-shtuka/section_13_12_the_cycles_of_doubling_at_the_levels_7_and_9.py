"""28 December 2026. Exact: the cycles of doubling on the units modulo 7 and 9, the order of 2, and for each
letter b the exponent k with b^k = p modulo N for the classes p of the units; which classes are powers of 2.

Statement of the paper: the paragraphs before Lemma 13.12.15a on the classes of the units and the cycles of doubling.
"""
from math import gcd
for N, letters in ((7, (3, 5)), (9, (2, 5))):
    units = [u for u in range(1, N) if gcd(u, N) == 1]
    seen, cycles = set(), []
    for u in units:
        if u in seen: continue
        c, x = [], u
        while x not in c:
            c.append(x); x = 2 * x % N
        cycles.append(sorted(c)); seen |= set(c)
    order2 = next(k for k in range(1, N) if pow(2, k, N) == 1)
    pow2 = sorted({pow(2, k, N) for k in range(order2)})
    print("N =", N, "cycles of doubling:", cycles, "order of 2:", order2, "powers of 2:", pow2)
    for b in letters:
        logs = {pow(b, k, N): k for k in range(6)}
        print("  letter", b, "exponent k with b^k = p:", {p: logs[p] for p in units}, "; k for p = 2:", logs[2])
