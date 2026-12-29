"""28 December 2026. Proposition 13.1.112 needs an automorphism tau of K = Q(zeta_L) over Q(i)
with tau^n = sigma_2, the Frobenius at 2 (fixing i, raising the odd-order roots of unity to the square). This lists,
for L = 28 and L = 36 and n = 1..12, whether such tau exists. Exact (integers). Gal(K/Q) = (Z/L)^x; the elements fixing
i are those congruent to 1 modulo 4; sigma_2 is the one congruent to 1 modulo 4 and to 2 modulo L/4.
"""
from math import gcd
for L in (28, 36):
    G = [t for t in range(1, L) if gcd(t, L) == 1 and t % 4 == 1]
    s2 = [t for t in G if t % (L // 4) == 2 % (L // 4)][0]
    order = next(k for k in range(1, 13) if pow(s2, k, L) == 1)
    ok = [n for n in range(1, 13) if any(pow(t, n, L) == s2 for t in G)]
    print(f"L = {L}: Gal(K/Q(i)) = {G}, sigma_2 = {s2} of order {order}; tau^n = sigma_2 solvable for n in {ok}")
