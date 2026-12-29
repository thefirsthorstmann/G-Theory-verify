"""The moment systems of the text in the signed classes x, at the primes given on the
command line (default 5 7 11 13 17 19 23).

For a tail G with its datum gamma (Lemma 13.4.5(ii)) and x in (F_p^*)^6,
    M_n^G(x) = sum_J sgn_gamma(J) (sum_k s_k(J) x_k)^n  (mod p),   s_k(J) = -1 for k in J and +1 otherwise.
Systems:  (R) tails I, Gc:  M_n = 0 for 1 <= n <= p - 2;
          (L) tail Gc if p = 1 (mod 4), tails Ga, Gb if p = 3 (mod 4):  M_n = 0 for 0 <= n <= p - 1, n != (p-1)/2.
The systems are homogeneous, so the solutions with x_1 = 1 are enumerated (every x_2, ..., x_6 in 1..p-1) and
each stands for p - 1 solutions; a pair (t, delta) is four vectors x (Proposition 13.4.45j).

Printed for each p: the solutions of each system; the pairs they give; for every such pair the class sums A(r)
from the definition and the congruences modulo p in the form (R_p), (L_p) (controls of Propositions 13.4.45i and
13.4.45j; the totals at p = 5, 7, 11, 13, 17 must be the row m = p of program 2: 748, 693, 60, 228, 96); then the
part at the prime 2 (modulus 4 at p = 5, 7, modulus 2 at p = 11, 13, none from 17 on), after which the pairs
must be exactly those that close by the equalities of Theorem 13.4.27 (298, 288, 60, 228, 96, and none at 19, 23);
last, the first equation of each tail in the ratios rho_k = delta_k t_(k+1)/t_(k-1), on the closing pairs.
"""
import itertools, sys
import numpy as np
EDGE = [(k, (k + 1) % 6) for k in range(6)]
POP = [bin(x).count("1") for x in range(64)]
EPAR = [sum(1 for a, c in EDGE if (J >> a) & 1 and (J >> c) & 1) & 1 for J in range(64)]
SIG = np.array([[-1 if (J >> k) & 1 else 1 for k in range(6)] for J in range(64)], dtype=np.int64)
GAMMA = {"I": 0, "Ga": 1, "Gb": 32, "Gc": 33}
NAME = {(0, 0): "I", (1, 0): "Ga", (0, 1): "Gb", (1, 1): "Gc"}
def sgn(b, J): return -1 if (EPAR[J] + POP[J & b]) & 1 else 1
SG = {G: np.array([sgn(GAMMA[G], J) for J in range(64)], dtype=np.int64) for G in GAMMA}
def tail(b): return NAME[(POP[b & 0b010101] & 1, POP[b & 0b101010] & 1)]
def class_sums(p, t, b):
    A = [0] * p; T = sum(t)
    for J in range(64):
        A[(T - 2 * sum(t[k] for k in range(6) if (J >> k) & 1)) % p] += sgn(b, J)
    return A
def systems(p):
    Rn = set(range(1, p - 1)); Ln = set(range(p)) - {(p - 1) // 2}
    return [("R", "I", Rn), ("R", "Gc", Rn)] + ([("L", "Gc", Ln)] if p % 4 == 1 else [("L", "Ga", Ln), ("L", "Gb", Ln)])
def solutions(p):
    sol = {(br, G): set() for br, G, _ in systems(p)}; first = {(br, G): 0 for br, G, _ in systems(p)}
    rest = np.array(list(itertools.product(range(1, p), repeat=3)), dtype=np.int64)
    head = np.ones((len(rest), 3), dtype=np.int64)
    for x2 in range(1, p):
        for x3 in range(1, p):
            head[:, 1] = x2; head[:, 2] = x3
            X = np.concatenate([head, rest], axis=1)
            c = (X @ SIG.T) % p; c2 = (c * c) % p
            for br, G, ns in systems(p):
                if 0 in ns and int(SG[G].sum()) % p != 0: continue
                keep = np.ones(len(X), dtype=bool)
                if 1 in ns: keep &= ((c @ SG[G]) % p == 0)
                if 2 in ns: keep &= ((c2 @ SG[G]) % p == 0)
                idx = np.nonzero(keep)[0]; first[(br, G)] += len(idx)
                if len(idx) == 0: continue
                cs = c[idx]; P = np.ones_like(cs); good = np.ones(len(idx), dtype=bool)
                for n in range(p):
                    if n in ns: good &= ((P @ SG[G]) % p == 0)
                    P = (P * cs) % p
                for i in idx[good]: sol[(br, G)].add(tuple(int(v) for v in X[i]))
    return sol, first
def pair_of(p, G, x):
    h = (p - 1) // 2
    t = tuple(v if v <= h else p - v for v in x); eps = [1 if v <= h else -1 for v in x]
    b = 0
    for k in range(6):
        g = -1 if (GAMMA[G] >> k) & 1 else 1
        if eps[(k - 1) % 6] * eps[(k + 1) % 6] * g < 0: b |= 1 << k
    return t, b
def interpolation_holds(p, trials, rng):
    """Proposition 13.4.45i on random pairs: A(r) = M_0 - sum_n r^n M_(p-1-n) (mod p), M_n = sum_J sgn(J) c(J)^n."""
    for _ in range(trials):
        t = [rng.randint(1, (p - 1) // 2) for _ in range(6)]; b = rng.randrange(64)
        A = class_sums(p, t, b); T = sum(t)
        cJ = [(T - 2 * sum(t[k] for k in range(6) if (J >> k) & 1)) % p for J in range(64)]
        M = [sum(sgn(b, J) * pow(cJ[J], n, p) for J in range(64)) % p for n in range(p)]
        if any((A[r] - M[0] + sum(pow(r, n, p) * M[p - 1 - n] for n in range(p))) % p for r in range(p)): return False
    return True
EXPECT_P = {5: 748, 7: 693, 11: 60, 13: 228, 17: 96}; EXPECT_C = {5: 298, 7: 288, 11: 60, 13: 228, 17: 96, 19: 0, 23: 0}
primes = [int(a) for a in sys.argv[1:]] or [5, 7, 11, 13, 17, 19, 23]
ok = True
import random
rng = random.Random(3103)
for p in primes:
    leg = [0] + [1 if pow(r, (p - 1) // 2, p) == 1 else -1 for r in range(1, p)]
    inter = interpolation_holds(p, 200, rng); ok &= inter
    print("p = %d: the interpolation formula of Proposition 13.4.45i on 200 random pairs: %s" % (p, inter))
    sol, first = solutions(p)
    pairs = {}
    for (br, G), S in sorted(sol.items()):
        mine = set()
        for x in S:
            for u in range(1, p):
                pr = pair_of(p, G, tuple(u * v % p for v in x)); mine.add(pr); pairs.setdefault(pr, set()).add(br)
        four = (len(S) * (p - 1) == 4 * len(mine)); ok &= four
        print("p = %d, (%s) tail %-2s: with x_1 = 1, %d vectors pass the moments of order 1 and 2 and %d solve the system;"
              " solutions %d, pairs %d, four vectors to a pair: %s" % (p, br, G, first[(br, G)], len(S), len(S) * (p - 1), len(mine), four))
    mm = 4 if p in (5, 7) else 2 if p in (11, 13) else 1
    form = True; nclose = 0; nrule = 0; agree = True; bycase = {}; rho_ok = {}
    for (t, b), brs in pairs.items():
        A = class_sums(p, t, b); G = tail(b)
        dR = [A[r] - A[1] for r in range(1, p)]; dL = [A[r] - A[0] - leg[r] * (A[1] - A[0]) for r in range(1, p)]
        tR = G in ("I", "Gc"); tL = (G == "Gc" and p % 4 == 1) or (G in ("Ga", "Gb") and p % 4 == 3)
        Rp = tR and all(v % p == 0 for v in dR); Lp = tL and A[0] % p == 0 and all(v % p == 0 for v in dL)
        form &= (Rp == ("R" in brs)) and (Lp == ("L" in brs))
        rule = (Rp and all(v % mm == 0 for v in dR)) or (Lp and all(v % mm == 0 for v in dL))
        Rex = tR and all(v == 0 for v in dR); Lex = tL and A[0] == 0 and all(v == 0 for v in dL)
        nrule += rule; nclose += (Rex or Lex); agree &= (rule == (Rex or Lex))
        if Rex or Lex:
            key = ("rational" if Rex else "character", G); bycase[key] = bycase.get(key, 0) + 1
            d = [-1 if (b >> k) & 1 else 1 for k in range(6)]
            rho = [d[k] * t[(k + 1) % 6] * pow(t[(k - 1) % 6], -1, p) % p for k in range(6)]     # rho[k-1] = rho_k
            a = (1 + rho[1] + rho[1] * rho[3]) % p; e = (1 + rho[2] + rho[2] * rho[4]) % p
            if G == "Ga": val = a
            elif G == "Gb": val = e
            elif G == "I": val = (t[0] * t[0] * a * a + t[1] * t[1] * e * e) % p
            else: val = (e + rho[1] * (rho[2] + rho[2] * rho[4] - 1) + rho[1] * rho[3] * (rho[2] * rho[4] - 1 - rho[2])) % p
            applies = not (G == "Gc" and Lex and p == 5)       # at p = 5 the order 2 is the excluded order of (L)
            if applies:
                rr = rho_ok.setdefault(key, [0, 0]); rr[0] += 1; rr[1] += (val == 0)
    good = form and agree and nrule == EXPECT_C.get(p, nrule) and len(pairs) == EXPECT_P.get(p, len(pairs))
    ok &= good
    print("   pairs that solve a system: %d; their class sums satisfy (R_p), (L_p) exactly as the systems say: %s" % (len(pairs), form))
    print("   with the part at the prime 2 (modulus %d): %d pairs; pairs that close by the equalities: %d; the same pairs: %s"
          % (mm, nrule, nclose, agree))
    print("   closing pairs by branch and tail:", sorted(bycase.items()))
    print("   the first equation in the ratios rho, [pairs tested, pairs where it holds]:", sorted(rho_ok.items()))
print("CONTROLS:", "PASS" if ok else "FAIL")
