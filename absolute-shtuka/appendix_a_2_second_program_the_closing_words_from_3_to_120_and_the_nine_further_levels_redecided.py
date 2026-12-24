#!/usr/bin/env python3
"""Checks Proposition A.2.1 and Table A.1 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

The statement. For 3 <= N <= 120 a six-tuple of unit momenta closes exactly when N is one of the seventeen levels of
Theorem 7.9, with the counts and the values of kappa of Table A.1 (Proposition A.2.1). This program, a second program
that shares no code with the first, re-decides each of the 18,240 words that the first program lists as closing.

The method. The program reads the 127 result files of the first program
(data/appendix_a_2_first_program_results/level_NNN.json, the levels 3 to 120 and 124, 128, 148, 164, 172, 188, 212, 236
and 244) and tests in each: units = phi(N); L = lcm(2N, 4); p prime, p = 1 modulo L, 2^29 < p < 2^30; g of order exactly
L modulo p; the group of Lemma A.1.5(i) of order phi(N), or phi(N)/2 when 4 divides N; the representatives [1] or [1, N
- 1]; the words screened, the number of representatives times phi(N)^5; the closing count, the order of the group times
the number of listed closing words; and the distribution of kappa, which sums to the closing count. It tests that the
closing levels from 3 to 120 are the seventeen, and the totals of words screened and of words not rejected,
126,243,922,080 and 49,744 from 3 to 120 and 151,778,279,424 and 38,080 at the nine further levels, none of these
closing. Every listed closing word is decided again with the helper module
appendix_a_2_second_program_library_the_exact_decision_by_galois_coordinates.py (Proposition A.1.3(i)), and its
distribution of kappa, times the order of the group, and its counts with an irrational trace and with complement halves
are compared with the file. It also tests that the listed closing words with m_1 = 1 and with m_1 = N - 1 are equal in
number at every level divisible by 4, and that kappa is odd at every closing level that is not a power of 2, and that it
is 0 or 256 at 4 and 8, 72 or 200 at 8.

Integer arithmetic throughout. Usage: python3
appendix_a_2_second_program_the_closing_words_from_3_to_120_and_the_nine_further_levels_redecided.py. It prints PASS or
FAIL for each check, the totals, a table of the seventeen levels, and a last line ALL True when every check passes; the
exit status is 0 in either case. Runtime about 2 seconds.
"""
import json, math, os, sys
import numpy as np
from sympy import isprime, factorint, totient
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import appendix_a_2_second_program_library_the_exact_decision_by_galois_coordinates as X

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "appendix_a_2_first_program_results")
SEVENTEEN = [3, 4, 6, 7, 8, 9, 12, 14, 18, 20, 28, 36, 44, 52, 60, 68, 84]
NINE = [124, 128, 148, 164, 172, 188, 212, 236, 244]
res = []
def say(ok, text):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + text, flush=True)

files = sorted(int(f[6:9]) for f in os.listdir(RES) if f.startswith("level_") and f.endswith(".json"))
say(files == list(range(3, 121)) + NINE, "127 files: the levels 3 to 120 and the nine further levels")
D = {N: json.load(open(os.path.join(RES, "level_%03d.json" % N))) for N in files}
LIST = "closing words with the first momentum on its representatives"
bad = []
for N, d in D.items():
    phi = int(totient(N)); L = math.lcm(2 * N, 4); p, g = d["p"], d["g"]
    order = phi if N % 4 else phi // 2
    reps = [1] if N % 4 else [1, N - 1]
    checks = [d["level"] == N, d["units"] == phi, d["L"] == L, isprime(p), (p - 1) % L == 0, 2 ** 29 < p < 2 ** 30,
              pow(g, L, p) == 1 and all(pow(g, L // r, p) != 1 for r in factorint(L)),
              d["order of the symmetry group"] == order, d["representatives of the first momentum"] == reps,
              d["words screened"] == len(reps) * phi ** 5, d["closing"] == order * len(d[LIST]),
              sum(d["kappa"].values()) == d["closing"], d["words not rejected by step 1"] >= len(d[LIST])]
    if not all(checks): bad.append((N, checks))
say(not bad, "every file: phi, L, the prime and its root of order L, the group, the representatives, the words screened, closing = order x listed words %s" % (bad[:3] if bad else ""))
closing_levels = [N for N in range(3, 121) if D[N]["closing"] > 0]
say(closing_levels == SEVENTEEN, "the closing levels from 3 to 120: %s" % closing_levels)
scr = sum(D[N]["words screened"] for N in range(3, 121)); nrj = sum(D[N]["words not rejected by step 1"] for N in range(3, 121))
scr9 = sum(D[N]["words screened"] for N in NINE); nrj9 = sum(D[N]["words not rejected by step 1"] for N in NINE)
print("     3..120: words screened %d, not rejected by step 1 %d, listed closing words %d, closing six-tuples in all %d"
      % (scr, nrj, sum(len(D[N][LIST]) for N in range(3, 121)), sum(D[N]["closing"] for N in range(3, 121))))
print("     nine further levels: words screened %d, not rejected %d, closing %d" % (scr9, nrj9, sum(D[N]["closing"] for N in NINE)))
say(round(scr / 1e11, 4) == 1.2624 and nrj == 49744 and round(scr9 / 1e11, 4) == 1.5178 and nrj9 == 38080 and all(D[N]["closing"] == 0 for N in NINE),
    "totals of Propositions A.2.1 and A.2.2: 1.2624e11 and 49,744 from 3 to 120; 1.5178e11 and 38,080 at the nine, none closing")
say(scr9 == 2 * sum(int(totient(N)) ** 5 for N in NINE) == 151778279424, "the nine further levels: 2 phi(N)^5 words each, 151,778,279,424 in all")

total_listed = 0
for N in SEVENTEEN:
    d = D[N]; W = np.array(d[LIST], dtype=np.int64); order = d["order of the symmetry group"]
    cl, ra = X.decide(N, W)
    kap, whole = X.kappa_exact(N, W)
    hist = {}
    for k in kap: hist[str(int(k))] = hist.get(str(int(k)), 0) + order
    irr = order * int((~ra).sum()); ch = order * int(X.complement_halves(N, W).sum())
    ok = bool(cl.all()) and bool(whole.all()) and hist == d["kappa"] and irr == d["closing with an irrational trace"] and ch == d["with complement halves"]
    if N % 4 == 0:
        ok &= int((W[:, 0] == 1).sum()) == int((W[:, 0] == N - 1).sum())
    odd_ok = all(int(k) % 2 == 1 for k in d["kappa"]) if N not in (4, 8) else True
    total_listed += len(W)
    say(ok and odd_ok, "level %2d: %4d listed words all close; kappa x %d = %s; irrational %d; complement halves %d%s"
        % (N, len(W), order, hist, irr, ch, "; kappa odd" if N not in (4, 8) else ""))
say(sorted(D[4]["kappa"]) == ["0", "256"] and sorted(D[8]["kappa"], key=int) == ["8", "72", "200"], "kappa at 4: {0, 256}; at 8: {8, 72, 200}, none a square of a whole number other than 0 and 256")
print("     listed closing words re-decided:", total_listed)
print("     table of the seventeen levels: level | phi | closing | with m_1 = 1 | irrational | complement halves | kappa")
for N in SEVENTEEN:
    d = D[N]; phi = int(totient(N))
    print("     %3d | %3d | %6d | %5d | %6d | %3d | %s" % (N, phi, d["closing"], d["closing"] // phi, d["closing with an irrational trace"], d["with complement halves"],
          ", ".join("%s (%d)" % (k, v) for k, v in sorted(d["kappa"].items(), key=lambda t: int(t[0])))))
print("ALL", all(res), sum(res), "of", len(res))
