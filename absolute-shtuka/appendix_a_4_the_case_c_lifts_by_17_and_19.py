"""Checks Proposition A.4.5 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

The statement. For p in {17, 19} and M one of the seventeen levels of Theorem 7.9 with p not dividing M, M not a power
of 2 and pM > 120, the 24 pairs (p, M), no six-tuple closes at pM in case (c) at p (Proposition A.4.5): no bad mu modulo
p with mu_1 = 1 (Table A.2) and closing six-tuple m' at M (Table A.1) have A_c = 0 for every c != 0 (mod p), A_c being
the sum of the terms zeta_4M^(2 s.m' + M k(s)) over the sign vectors s with s.mu = c (mod p) (Lemmas A.3.18 and
A.3.4(iii)). Over the 24 pairs and (17, 8) and (19, 8) the program tests 30,885,388,800 pairs of a kept mu and one
closing six-tuple from each orbit of m' -> um', u = 1 (mod 4) (Lemma A.3.18(ii)), the equivalent of 185,028,357,120 in
the full lists, and none has every nonzero class sum zero.

The method. The kernel appendix_a_4_the_case_c_lifts_by_17_and_19_kernel.c, compiled beside this program as
appendix_a_4_the_case_c_lifts_by_17_and_19_kernel (the compile line is in its opening comment), reduces each A_c to
F_ell, ell = 1 (mod 4M), and keeps the mu without a nonzero class of one sign vector (703,680 at 17 and 1,013,760 at 19,
the bad ones); every pair whose images all vanish is decided here exactly modulo the 4M-th cyclotomic polynomial, and
its six-tuple rebuilt at N = pM is tested exactly modulo Phi_4N. The prime ell, its root and the exact closing test are
taken from appendix_a_5_every_word_at_143_and_182.py. The closing six-tuples are read from
data/appendix_a_3_the_closing_six_tuples_of_table_a_1_and_hash_tables/.

Controls: 3,072, 1,920 and 384 pairs with every nonzero class sum exactly zero at (3, 20), (5, 12) and (7, 12), from the
full lists and from the orbit representatives times the orbit size, which times phi(p) are the 6,144, 7,680 and 2,304
case-(c) six-tuples of Remark A.3.21; every such pair, rebuilt at N, closes; none at (3, 4), (5, 4), (7, 4), (11, 4),
(13, 4), (17, 4) and (3, 28); and the numbers of kept mu at 3, 5 and 7 against Table A.2.

Usage: python3 appendix_a_4_the_case_c_lifts_by_17_and_19.py [THREADS] (4 by default). It prints the controls, one line
per pair (p, M) and a summary line; the exit status is 0 in every case. Runtime about 4 minutes with 7 threads. The
kernel's input and output files are written beside the program and removed after each pair.
"""
import os, subprocess, sys, time
from math import gcd
from sympy import cyclotomic_poly, Poly, symbols
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from appendix_a_5_every_word_at_143_and_182 import prime_and_root, closes_exactly, SIGNS, KS
DATA = os.path.join(HERE, "data", "appendix_a_3_the_closing_six_tuples_of_table_a_1_and_hash_tables")
K = os.path.join(HERE, "appendix_a_4_the_case_c_lifts_by_17_and_19_kernel")
X = symbols('x')


def wpath(name):
    return os.path.join(HERE, name)


def words_at(M):
    return [tuple(map(int, l.split())) for l in open(os.path.join(DATA, "closing_words_at_%03d.txt" % M)) if l.strip()]


def scalings(M):
    """the units u of Z/M that lift to u = 1 mod 4 (mod 4M): all units when 4 does not divide M, else those = 1 mod 4"""
    us = [u for u in range(1, M) if gcd(u, M) == 1]
    return [u for u in us if M % 4 or u % 4 == 1]


def orbit_reps(M, ws):
    S, U, reps, seen = set(ws), scalings(M), [], set()
    union, free = True, True
    for m in ws:
        if m in seen:
            continue
        orb = {tuple((u * x) % M for x in m) for u in U}
        free &= len(orb) == len(U)
        union &= orb <= S
        seen |= orb
        reps.append(min(orb))
    return sorted(reps), len(U), union, free


def kernel(p, M, ws, threads, tag):
    l, g = prime_and_root(4 * M)
    fi, fo = wpath("appendix_a_4_case_c_lifts_in_%s.txt" % tag), wpath("appendix_a_4_case_c_lifts_out_%s.txt" % tag)
    with open(fi, "w") as fh:
        fh.write("".join("%d %d %d %d %d %d\n" % w for w in ws))
    out = subprocess.run([K, str(p), str(M), str(l), str(g), fi, str(threads), fo], capture_output=True, text=True,
                         check=True).stdout.split()
    d = dict(zip(out[0::2], map(int, out[1::2])))
    surv = [tuple(map(int, x.split())) for x in open(fo) if x.strip()]
    os.remove(fi); os.remove(fo)
    return d, surv


def class_sums_vanish(p, M, mu, mp, phiM):
    """exact: every A_c (c != 0) reduced modulo the 4M-th cyclotomic polynomial is zero"""
    L4 = 4 * M
    hist = {}
    for s, k in zip(SIGNS, KS):
        c = sum(a * b for a, b in zip(s, mu)) % p
        if c == 0:
            continue
        e = (2 * sum(a * b for a, b in zip(s, mp)) + M * k) % L4
        h = hist.setdefault(c, [0] * L4); h[e] += 1
    for h in hist.values():
        r = Poly(list(reversed(h)), X).rem(phiM)
        if not r.is_zero:
            return False
    return True


def decide(p, M, ws, surv):
    """each survivor of the kernel: exact class sums, and closure of the word rebuilt at N = pM"""
    N = p * M
    phiM = Poly(cyclotomic_poly(4 * M, X), X)
    phiN = [int(c) for c in Poly(cyclotomic_poly(4 * N, X), X).all_coeffs()]
    ip, iM = pow(M, -1, p), pow(p, -1, M)
    exact, closing = 0, 0
    for t in surv:
        mu, mp = t[:6], ws[t[6]]
        if class_sums_vanish(p, M, mu, mp, phiM):
            exact += 1
            m = tuple((a * M * ip + (p * b % M) * p * iM) % N for a, b in zip(mu, mp))
            closing += closes_exactly(N, m, phiN)[0]
    return exact, closing


def main(threads):
    t0 = time.time(); ok = {}
    print("Proposition A.4.5, the positive controls, full lists and orbit representatives:")
    want = {(3, 20): 3072, (5, 12): 1920, (7, 12): 384}
    badmu = {3: 32, 5: 1024, 7: 7744}
    c1 = c2 = True; c4 = []
    for (p, M), w in want.items():
        ws = words_at(M)
        d, surv = kernel(p, M, ws, threads, "c_full_%d_%d" % (p, M))
        ex, cl = decide(p, M, ws, surv)
        reps, ou, union, free = orbit_reps(M, ws)
        dr, survr = kernel(p, M, reps, threads, "c_reps_%d_%d" % (p, M))
        exr, clr = decide(p, M, reps, survr)
        c1 &= ex == w and exr * ou == w and union and free
        c2 &= cl == ex and clr == exr
        c4.append((p, d["mu_kept"], badmu[p]))
        print("   (%d,%2d) full: words %5d kept mu %5d of %5d pairs %9d filter survivors %5d exact %5d closing rebuilt %5d (want %d)"
              " | reps %4d x orbit %2d (union %s, free %s): exact %4d -> %5d"
              % (p, M, len(ws), d["mu_kept"], d["mu_total"], d["pairs"], d["survivors"], ex, cl, w, len(reps), ou, union, free,
                 exr, exr * ou))
    ok["C1"], ok["C2"] = c1, c2
    print("Proposition A.4.5, the negative controls (full lists):")
    c3 = True
    for p, M in ((3, 4), (5, 4), (7, 4), (11, 4), (13, 4), (17, 4), (3, 28)):
        ws = words_at(M)
        d, surv = kernel(p, M, ws, threads, "n_%d_%d" % (p, M))
        ex, cl = decide(p, M, ws, surv)
        c3 &= ex == 0
        print("   (%d,%2d): words %5d kept mu %7d pairs %11d filter survivors %d exact %d" % (p, M, len(ws), d["mu_kept"], d["pairs"],
                                                                                     d["survivors"], ex))
    ok["C3"] = c3
    print("Proposition A.4.5, the kept mu (no nonzero class of size 1) against the bad mu of Table A.2: %s" % c4)
    print("Proposition A.4.5, the case-(c) lifts by 17 and 19 over the levels of Theorem 7.9 with pM > 120 (orbit representatives):")
    levels = [7, 8, 9, 12, 14, 18, 20, 28, 36, 44, 52, 60, 68, 84]
    total_pairs, total_exact, njobs, red_ok = 0, 0, 0, True
    for p in (17, 19):
        for M in levels:
            if M % p == 0 or p * M <= 120:
                continue
            ws = words_at(M)
            reps, ou, union, free = orbit_reps(M, ws)
            red_ok &= union and free and len(reps) * ou == len(ws)
            t1 = time.time()
            d, surv = kernel(p, M, reps, threads, "m_%d_%d" % (p, M))
            ex, cl = decide(p, M, reps, surv)
            total_pairs += d["pairs"]; total_exact += ex; njobs += 1
            print("   (%d,%2d) N %5d: words %5d reps %4d x %2d | kept mu %7d of %7d | pairs %11d | filter survivors %d exact %d"
                  " closing %d | %.0f s" % (p, M, p * M, len(ws), len(reps), ou, d["mu_kept"], d["mu_total"], d["pairs"],
                                            d["survivors"], ex, cl, time.time() - t1), flush=True)
    print("Proposition A.4.5: positive controls %s rebuilt closing %s negative controls %s | orbit reduction exact %s | main pairs (p, M) %d, pairs tested %d, pairs with every"
          " nonzero class sum zero %d | %.0f s" % (ok["C1"], ok["C2"], ok["C3"], red_ok, njobs, total_pairs, total_exact,
                                                  time.time() - t0))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
