"""27 December 2026. The census of ordered pairs (N1, N2) of distinct odd levels up to 99
under a rule fixed before this program was written. Integers only.

Pinned: (7, 9) satisfies C1 to C4 (asserted first); for each fact, the number of pairs satisfying it; the pairs
satisfying all four; a second sweep over the bases 2..200 for the base-dependent facts C2a, C3, C4.
"""
import sys
from math import gcd

LIM = 99


def units(N):
    return [r for r in range(1, N) if gcd(r, N) == 1]


def order(b, N):
    k, x = 1, b % N
    while x != 1:
        x = x * b % N
        k += 1
    return k


def phi(N):
    return len(units(N))


def C1(N1, N2, variant=False):
    f1, f2 = order(2, N1), order(2, N2)
    g1, g2 = phi(N1) // f1, phi(N2) // f2
    if g2 != 1:
        return False
    if variant:
        return g1 >= 2 and f2 % f1 == 0 and pow(2, f1, N2) == N2 - 1
    return g1 == 2 and f2 % f1 == 0 and f2 == 2 * f1 and pow(2, f1, N2) == N2 - 1


def digits(N1, b):
    return {r: (b * r) // N1 for r in units(N1)}


def C2(N1, N2, b):
    d = digits(N1, b)
    g1 = phi(N1) // order(2, N1)
    return g1 == 2 and len(set(d.values())) == len(d)


def cosets(N1):
    H = set()
    x = 1
    while True:
        H.add(x)
        x = 2 * x % N1
        if x == 1:
            break
    return H, set(units(N1)) - H


def C3(N1, N2, b):
    """returns (a, b, c, d) as booleans"""
    if gcd(b, N1) != 1:
        return (False,) * 4
    g1 = phi(N1) // order(2, N1)
    if g1 != 2 or order(b, N1) != phi(N1):
        return (False,) * 4
    d = digits(N1, b)
    if len(set(d.values())) != len(d):
        return (False,) * 4
    P, M = cosets(N1)
    n = phi(N1)
    line = [d[pow(b, j, N1)] for j in range(n)]
    chords = {frozenset((line[j], line[(j + 1) % n])) for j in range(n)}
    mirror = lambda c: len(c) == 2 and sum(c) == N2
    c_ok = not any(mirror(c) for c in chords)
    f = order(2, N1)
    found = False
    d_ok = True
    for x in P:
        for y in M:
            for first in (0, 1):
                xx, yy = x, y
                vis = [frozenset((d[xx], d[yy]))]
                foot = first
                for step in range(2 * f - 1):
                    if foot == 0:
                        xx = 2 * xx % N1
                    else:
                        yy = 2 * yy % N1
                    foot ^= 1
                    vis.append(frozenset((d[xx], d[yy])))
                traces = len(set(vis)) == 2 * f and set(vis) == chords
                found = found or traces
                if not any(mirror(c) for c in vis) and not traces:
                    d_ok = False
    return (True, found, c_ok, d_ok)


def C4(N1, N2, b):
    d = digits(N1, b)
    U2 = set(units(N2))
    if len(set(d.values())) != len(d) or set(d.values()) != U2:
        return (False, False, False)
    inv = {v: r for r, v in d.items()}
    F1 = {v: d[2 * inv[v] % N1] for v in U2}
    F1inv = {w: v for v, w in F1.items()}
    tau = {k: (2 * F1inv[k]) % N2 for k in U2}
    moved = [k for k in U2 if tau[k] != k]
    is_tr = len(moved) == 2 and tau[moved[0]] == moved[1] and tau[moved[1]] == moved[0]
    return (True, is_tr, is_tr and sum(moved) == N2)


# (7, 9) by the paper's statements
assert C1(7, 9) and C2(7, 9, 10) and C3(7, 9, 10) == (True,) * 4 and C4(7, 9, 10) == (True,) * 3, "(7, 9) fails"
d7 = digits(7, 10)
print("check (7, 9), base 10: digits", [d7[pow(10, j, 7)] for j in range(6)], "C1..C4 all hold")

pairs = [(a, b) for a in range(3, LIM + 1, 2) for b in range(3, LIM + 1, 2) if a != b]
print(f"ordered pairs of distinct odd levels 3..{LIM}: {len(pairs)}")
cnt = {k: [] for k in ("C1", "C1'", "C2", "C3a", "C3b", "C3c", "C3d", "C3", "C4a", "C4b", "C4c", "C4", "ALL")}
for N1, N2 in pairs:
    b = N2 + 1
    c1 = C1(N1, N2)
    c1v = C1(N1, N2, True)
    c2 = C2(N1, N2, b)
    c3 = C3(N1, N2, b)
    c4 = C4(N1, N2, b)
    for k, v in (("C1", c1), ("C1'", c1v), ("C2", c2), ("C3a", c3[0]), ("C3b", c3[1]), ("C3c", c3[2] and c3[0]),
                 ("C3d", c3[3] and c3[0]), ("C3", all(c3)), ("C4a", c4[0]), ("C4b", c4[1]), ("C4c", c4[2]),
                 ("C4", c4[0] and c4[1])):
        if v:
            cnt[k].append((N1, N2))
    if c1 and c2 and all(c3) and c4[0] and c4[1]:
        cnt["ALL"].append((N1, N2))
print("Primary rule, base b1 = N2 + 1: number of ordered pairs satisfying each fact")
for k, v in cnt.items():
    print(f"  {k:4s}: {len(v):5d}" + ("   " + str(v) if len(v) <= 40 else ""))

print("Second sweep: bases b1 = 2..200 prime to N1, for the pairs satisfying C1")
for N1, N2 in cnt["C1"]:
    bs3 = [b for b in range(2, 201) if gcd(b, N1) == 1 and all(C3(N1, N2, b))]
    bs4 = [b for b in range(2, 201) if gcd(b, N1) == 1 and all(C4(N1, N2, b)[:2])]
    both = sorted(set(bs3) & set(bs4))
    print(f"  ({N1}, {N2}): C3 at {len(bs3)} bases {bs3[:12]}; C4 at {len(bs4)} bases {bs4[:12]}; both at {both}")
c1pairs_any = [(N1, N2) for N1, N2 in pairs if C1(N1, N2, True)]
print("Pairs satisfying C1' (two or more legs):", c1pairs_any)
sys.exit(0)
