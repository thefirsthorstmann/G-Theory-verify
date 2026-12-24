#!/usr/bin/env python3
"""Checks Table A.3 (the column Q), used in the proof of Proposition A.4.3 of C. Horstmann, "The Absolute Shtuka on
Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Let p be an odd prime with p^e dividing the level exactly, e >= 2, and q = p^(e-1). For a lift mu~ modulo
p^e of a bad six-tuple mu modulo q (Definition A.3.3) and w(s) = s.mu~ mod p^e, condition Q of Lemma A.4.2(iii) asks
that for every c != 0 (mod q) the p sub-classes c + qk, k modulo p, are all occupied or none holds exactly one sign
vector. Table A.3 gives, at p^e = 9, 27, 81, 25, 125, 49, 121, 169, 289, 361, 529, 841 and 961, the bad normal forms
modulo p^(e-1), their lifts, the lifts that satisfy Q, and the number of these admitting each case (a'), (b') and (c')
of Lemma A.4.2(ii) by occupancy alone; the rows from 121 to 961 enter the proof of Proposition A.4.3.

The method. The kernel appendix_a_4_the_lifts_that_satisfy_q_kernel.c, compiled beside this program as
appendix_a_4_the_lifts_that_satisfy_q_kernel (the compile line is in its opening comment), counts the lifts that satisfy
Q. This driver first runs two controls. Every closing six-tuple at 9, 18 and 36, where 3^2 divides the level exactly,
satisfies Q modulo 9, tested directly on m mod 9 by a Python statement of Q written apart from the kernel (the closing
six-tuples are read from data/appendix_a_3_the_closing_six_tuples_of_table_a_1_and_hash_tables/). At the moduli 9, 25
and 27 the kernel's results are compared with a Python enumeration of every mu modulo q1 with first entry 1 and every
lift, with no normal forms; the counts differ by the size of the normalizing group, so the comparison is of the sets of
bad mu with a passing lift, read up to that group. Then the kernel runs at every row of Table A.3 and its count line and
first five passing lifts are printed. The kernel runs at the lowest priority but one (nice -n 10).

Usage: python3 appendix_a_4_the_lifts_that_satisfy_q.py THREADS. A last line HOLD or FAILS for the controls; the exit
status is 0 in every case, and the counts of Table A.3 are read from the printed lines. Runtime about 33 minutes with 4
threads, of which the Python enumeration at 25 and 27 takes most.
"""
import sys, os, subprocess, itertools, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from appendix_a_3_library_the_closing_six_tuples_of_table_a_1_expanded_and_tested_exactly import SIGNS

HERE = os.path.dirname(os.path.abspath(__file__))


def passes_Q(mt, p, e):
    q1, q = p ** (e - 1), p ** e
    w = [sum(s[j] * mt[j] for j in range(6)) % q for s in SIGNS]
    cnt = {}
    for v in w:
        cnt[v] = cnt.get(v, 0) + 1
    for v in w:
        if v % q1 and cnt[v] == 1:
            c = v % q1
            if any(cnt.get(c + q1 * k, 0) == 0 for k in range(p)):
                return False
    return True


def bad(mu, mod):
    cnt = {}
    for s in SIGNS:
        v = sum(s[j] * mu[j] for j in range(6)) % mod
        cnt[v] = cnt.get(v, 0) + 1
    return all(c != 1 for c in cnt.values())


def canon(mu, mod):
    """Normal form under scaling, signs of entries and order: least sorted sign-normalized tuple."""
    best = None
    for u in range(1, mod):
        if math.gcd(u, mod) != 1:
            continue
        t = sorted(min((u * x) % mod, (-u * x) % mod) for x in mu)
        if best is None or t < best:
            best = t
    return tuple(best)


def main(threads):
    ok_all = True
    for N in (9, 18, 36):
        W = [tuple(map(int, l.split())) for l in open(os.path.join(HERE, "data", "appendix_a_3_the_closing_six_tuples_of_table_a_1_and_hash_tables", f"closing_words_at_{N:03d}.txt"))]
        fails = sum(1 for w in W if not passes_Q([x % 9 for x in w], 3, 2))
        print(f"Table A.3, control at level {N}: {len(W)} closing words, {fails} fail Q modulo 9 {'HOLDS' if fails == 0 else 'FAILS'}")
        ok_all &= fails == 0
    for (p, e) in ((3, 2), (5, 2), (3, 3)):
        q1, q = p ** (e - 1), p ** e
        units1 = [a for a in range(1, q1) if math.gcd(a, p) == 1]
        passing_mu = set()
        npass = 0
        for rest in itertools.product(units1, repeat=5):
            mu = (1,) + rest
            if not bad(mu, q1):
                continue
            for ks in itertools.product(range(p), repeat=5):
                mt = (1,) + tuple(mu[j + 1] + q1 * ks[j] for j in range(5))
                if passes_Q(mt, p, e):
                    npass += 1
                    passing_mu.add(canon(mu, q1))
        out = subprocess.run([os.path.join(HERE, "appendix_a_4_the_lifts_that_satisfy_q_kernel"), str(p), str(e), str(threads)],
                             capture_output=True, text=True, check=True).stdout
        kpass = set()
        for l in out.splitlines():
            if l.startswith("pass:"):
                mt = list(map(int, l.split()[1:]))
                kpass.add(canon([x % q1 for x in mt], q1))
                assert passes_Q(mt, p, e)
        last = out.splitlines()[-1]
        nk = int(last.split("bad normal forms with a passing lift ")[1])
        both = (nk == 0) == (npass == 0) and kpass <= passing_mu
        ok_all &= both
        print(f"Table A.3, the kernel against every lift, modulus {q}: Python every lift: {npass} passing lifts, {len(passing_mu)} normal forms of mu; "
              f"kernel: {last.split(': ', 1)[1]}; kernel's printed passes all pass the Python test and lie in the "
              f"Python set {'HOLDS' if both else 'FAILS'}", flush=True)
    for (p, e) in ((3, 2), (3, 3), (3, 4), (5, 2), (5, 3), (7, 2), (11, 2), (13, 2), (17, 2), (19, 2), (23, 2),
                   (29, 2), (31, 2)):
        t0 = time.time()
        out = subprocess.run(["nice", "-n", "10", os.path.join(HERE, "appendix_a_4_the_lifts_that_satisfy_q_kernel"), str(p), str(e),
                              str(threads)], capture_output=True, text=True, check=True).stdout
        lines = out.splitlines()
        print(lines[-1] + f"  [{time.time() - t0:.1f} s]", flush=True)
        for l in lines[:-1][:5]:
            print("   ", l)
    print("controls:", "HOLD" if ok_all else "FAIL")


if __name__ == "__main__":
    main(int(sys.argv[1]))
