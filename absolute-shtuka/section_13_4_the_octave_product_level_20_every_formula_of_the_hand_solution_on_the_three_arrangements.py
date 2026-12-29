"""28 December 2026 (UTC). The hand solution of the closing pairs at level 20 on the multiset
{1,1,1,2,2,2} (Proposition 13.4.43i), every displayed formula checked on all sign data, exact integers.
R = the places of the class 1, in the three arrangements O = {1,3,5}, C = {1,2,3}, E = {1,2,4}.
 (1) the coefficients rho1, rho2, rho3, sigma1, sigma2, m, q as written in the text;
 (2) the formulas for a - b, for A(0) and for a in the free signs, by tail, and rho2 + sigma1 on the tail Gc;
 (3) the solutions listed in the text, with the value of F (rational branch) or of a (F = a sqrt 5);
 (4) kappa = |F^2| computed in Z[zeta_5] by multiplication (a test of closing independent of section_13_4_the_octave_product_level_20_the_two_equations_on_two_blocks_of_three_and_the_count_298), for all
     20 placements and for one class on six places, by tail and branch, against the table of the text."""
from itertools import product, combinations
from collections import Counter
EDGES = [(k, (k + 1) % 6) for k in range(6)]
SUB = [tuple(k for k in range(6) if (m >> k) & 1) for m in range(64)]
DATA = list(product((1, -1), repeat=6))
def sgn(J, d):
    s = 1
    for k in J: s *= d[k]
    for a, b in EDGES:
        if a in J and b in J: s = -s
    return s
def tail(d): return {(1, 1): "I", (-1, 1): "Ga", (1, -1): "Gb", (-1, -1): "Gc"}[(d[0] * d[2] * d[4], d[1] * d[3] * d[5])]
def name(d): return "".join("+" if s == 1 else "-" for s in d)
def coeffs(R, d):
    c = {}
    for J in SUB:
        i = sum(1 for k in J if k in R); c[(i, len(J) - i)] = c.get((i, len(J) - i), 0) + sgn(J, d)
    return [c[k] for k in ((1, 0), (2, 0), (3, 0), (0, 1), (0, 2), (1, 1), (2, 1))]
def trace(t, d):
    A = [0] * 5
    for J in SUB: A[sum(-t[k] if k in J else t[k] for k in range(6)) % 5] += sgn(J, d)
    return A
def square(A):                                # F^2 when it is rational, otherwise None
    B = [0] * 5
    for i in range(5):
        for j in range(5): B[(i + j) % 5] += A[i] * A[j]
    return B[0] - B[1] if B[1] == B[2] == B[3] == B[4] else None
def text_O(d):                                # returns coefficients, a - b, A(0), a, rho2 + sigma1 as in the text
    r1, s1, e = d[0] + d[2] + d[4], d[1] + d[3] + d[5], d[0] * d[2] * d[4]
    P = d[0] * d[3] + d[2] * d[5] + d[4] * d[1]; m = 2 * P - r1 * s1
    amb = s1 - r1 if e == 1 else 2 - 2 * m - r1 - s1
    return [r1, e * r1, e, s1, e * s1, m, e * m], amb, 2 * (e * r1 + s1), 1 + e * m + e * s1, s1 - r1, (e != -1 or amb % 4 == 2)
def text_C(d):
    x, y, z, u, v, w = d; p, s, q, t, L, e = x * z, x + z, u * w, u + w, (x - z) * (u - w), x * z * v
    co = [s + y, p - y * s, p * y, t + v, q - v * t, s * v + y * t + y * v + L, v * (p - y * s) - p * t - y * L]
    amb = 2 * (1 - p * q) - (2 + q) * s - (1 + 2 * p) * t if e == 1 else 2 * q - q * s + t - 2 * L
    A0 = 2 * (2 * p - q * s + t) if e == 1 else 2 * (q * s + t)
    a = 2 + q - q * s - 2 * p * t + L if e == 1 else q - q * s - L
    return co, amb, A0, a, q * s + t, (v, y) == (e * p, e * q)
def text_E(d):
    x, y, w, z, u, v = d; e = x * w * u
    co = [x + y + z, -x * y + z * (x + y), -x * y * z, u + v + w, -u * v + w * (u + v),
          (x + y + z) * (u + v + w) - 2 * (x * v + y * w + z * w + z * u), u * (-x * y - x * z - y * z) + (v + w) * (x * y - x * z + y * z)]
    if e == 1: amb = 2 - 3 * y - z + 2 * y * z - 2 * u if x == 1 else 2 - y - 3 * z - 2 * y * z - 4 * u * y * z
    else: amb = -2 + y - z - 4 * u * y if x == 1 else 2 - y + z + 2 * u + 4 * u * z
    a = (2 + x - x * y + x * z + u * y - u * z - u * x * y - u * x * z - 2 * u * y * z + 2 * x * y * z * u if e == 1
         else -x + x * y - x * z - u * y + u * z - u * x * y - u * x * z)
    return co, amb, 2 * (co[1] + co[3]), a, x * (z - y) + u * (1 - x), (w, v) == (e * x * u, e * y * z)
REP = {"O": ((0, 2, 4), text_O), "C": ((0, 1, 2), text_C), "E": ((0, 1, 3), text_E)}
LIST = {"C": {"+++-+-": -9, "-+-+++": 11, "+--+--": -9, "--+--+": -9, "+----+": -1, "--++--": -1,
              "++++--": -5, "+++--+": -5, "+---+-": -5, "--+-+-": -5,
              "+-+---": "a=-1", "---+-+": "a=3", "++-++-": "a=-5", "++--++": "a=3", "-++++-": "a=3", "-++-++": "a=-5"},
        "E": {"++----": -11, "+-+++-": 1, "-+++-+": 1, "----++": 9, "+--+++": 5, "--+-+-": 5,
              "++-++-": "a=-3", "++++--": "a=1", "+---+-": "a=1", "+-+---": "a=-3", "--++++": "a=5", "-+---+": "a=1"}}
O = {"++++++": 11, "------": "a=7"}
for i in (0, 2, 4):
    for j in (1, 3, 5):
        opp = j == (i + 3) % 6
        O[name([1 if k in (i, j) else -1 for k in range(6)])] = -9 if opp else -1
        O[name([-1 if k in (i, j) else 1 for k in range(6)])] = "a=-5" if opp else "a=3"
LIST["O"] = O
ok = True
for key, (R, text) in REP.items():
    t = [1 if k in R else 2 for k in range(6)]; sol = {}
    for d in DATA:
        A = trace(t, d); F2 = square(A)
        if d[0] * d[1] * d[2] * d[3] * d[4] * d[5] == -1:
            ok &= A[0] == 0 and A[4] == -A[1] and A[3] == -A[2] and F2 is None; continue
        c = coeffs(R, d); a = 1 + c[6] + c[4]; b = c[0] + c[2] + c[5]
        co, amb, A0, af, rs, extra = text(d)
        ok &= A == [2 * (c[1] + c[3]), a, b, b, a] and co == c and amb == a - b and A0 == A[0] and af == a and extra
        ok &= sum(A) in (16, -16, 0) and (sum(A) != 0) == (tail(d) == "I")
        if tail(d) == "Gc": ok &= rs == c[1] + c[3]
        rat = a == b; cha = tail(d) == "Gc" and c[1] + c[3] == 0
        ok &= (rat or cha) == (F2 is not None) and not (rat and cha)
        if rat: ok &= F2 == (A[0] - a) ** 2; sol[name(d)] = A[0] - a
        elif cha: ok &= F2 == 5 * a * a and A[0] == 0 and b == -a; sol[name(d)] = "a=%d" % a
    print("R = %s: %d closing sign data; equal to the list of the text: %s" % (key, len(sol), sol == LIST[key]))
    ok &= sol == LIST[key]
    for k in sorted(sol, reverse=True): print("   ", k, tail([1 if ch == "+" else -1 for ch in k]), sol[k])
print("\nall 20 placements and one class on six places, kappa by tail and branch, exact in Z[zeta_5]:")
kinds = {}; hist = Counter(); tb = Counter()
def record(t, label):
    cnt = Counter()
    for d in DATA:
        A = trace(t, d); F2 = square(A)
        if F2 is not None:
            br = "rational" if A[1] == A[2] == A[3] == A[4] else "not rational"
            cnt[(tail(d), br, abs(F2))] += 1; hist[abs(F2)] += 1; tb[(tail(d), br)] += 1
    kinds.setdefault(label, Counter())[tuple(sorted(cnt.items()))] += 1
for R in combinations(range(6), 3):
    e = sum(1 for a, b in EDGES if a in R and b in R)
    record([1 if k in R else 2 for k in range(6)], {0: "O odd or even places", 2: "C three consecutive", 1: "E edge and one apart"}[e])
record([1] * 6, "one class"); record([2] * 6, "one class")
for label in sorted(kinds):
    for cnt, mult in kinds[label].items(): print("  %s: %d placements, each with %s" % (label, mult, dict(cnt)))
print("  kappa over the 298 pairs:", dict(sorted(hist.items())), "total", sum(hist.values()))
print("  by tail and branch:", dict(sorted(tb.items())))
ok &= dict(hist) == {1: 60, 5: 42, 25: 48, 45: 54, 81: 36, 121: 20, 125: 30, 225: 6, 245: 2}
ok &= dict(tb) == {("I", "rational"): 116, ("Gc", "rational"): 54, ("Gc", "not rational"): 128}
print("every formula, every list and every count of the text holds:", ok)
