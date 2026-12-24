#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.5(vii) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.5(vii), for the triple (5, 7, 9): no closing level N with v2(N) = 2 has the components 5, 7
and 9 (the level 1260 = 4.9.5.7). The component 7 is held at a representative and the tuples at 5 and 9 that pass the
pairs with it are joined: 48,753,300 configurations, of which 30,560,478 pass the third pair, and none passes; the
linear-algebra method agrees on 18,779 sampled configurations (with 2,000 more in
appendix_a_5_second_program_the_odd_triple_5_7_9_on_further_samples.py).

The method. In order: A3, the pair test of appendix_a_5_the_odd_triples_kernel (mode Q) against
appendix_a_5_the_component_pair_sieve_kernel (mode X) on 5,000 seeded pairs; B, the full survivor lists at (7, 5) and
(7, 9) by appendix_a_5_the_component_pair_sieve_kernel (mode P, no cap), with their totals against those recorded in
data/appendix_a_5_the_component_pair_sieve.out.txt; A2, the odd triple (mode T) against the code counts recorded by
appendix_a_5_three_odd_components_at_a_2.py in data/appendix_a_5_three_odd_components_at_a_2.out.txt, line by line; A1,
the odd triple against the exact method, triple by triple, on seeded samples (1,000 at (7, 5, 9), 500 at (11, 7, 3), 500
at (11, 7, 5)); C, the join of every (y, z) for every representative and characters (mode J); D, the exact method on every
survivor of C and on every sampled triple of C, codes compared. Work files go to work/t9s2_tmp/; the survivor lists stay
in work/ for appendix_a_5_second_program_the_odd_triple_5_7_9_on_further_samples.py. Run it after
appendix_a_5_the_component_pair_sieve.py:
    python3 -B appendix_a_5_the_odd_triple_5_7_9.py

The program prints its counts, TOTAL U and the method agreement and does not assert them. Runtime about 30 minutes.
"""
import os, re, sys, random, subprocess, time
from itertools import product
from multiprocessing import Pool
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from appendix_a_5_three_odd_components_at_a_2 import exact, rd, W
PK = os.path.join(HERE, "appendix_a_5_the_component_pair_sieve_kernel"); OK3 = os.path.join(HERE, "appendix_a_5_the_odd_triples_kernel")
j = lambda t: " ".join(map(str, t)); TMP = W("t9s2_tmp"); os.makedirs(TMP, exist_ok=True)


def run(args): return subprocess.run(args, capture_output=True, text=True, check=True).stdout


def codes_file(mode, lines, tag, extra=()):
    fi, fo = os.path.join(TMP, "in_%s.txt" % tag), os.path.join(TMP, "out_%s.txt" % tag)
    with open(fi, "w") as fh: fh.write("".join(lines))
    run([PK if mode == "X" else OK3, mode] + list(extra) + [fi, fo])
    out = [int(x) for x in open(fo).read().split()]; os.remove(fi); os.remove(fo); return out


def ex(a): return exact(*a)


def main():
    t0 = time.time(); rng = random.Random(20261223)
    reps = {(Xv, c): rd(W("single_reps_%d_chi%d.txt" % (Xv, c))) for Xv in (7, 11) for c in (0, 1)}
    cand = {(Yv, c): rd(W("single_cand_%d_chi%d.txt" % (Yv, c))) for Yv in (3, 5, 7, 9) for c in (0, 1)}
    # A3
    L = []
    for _ in range(5000):
        cz, cy = rng.randrange(2), rng.randrange(2)
        L.append("3 2 5 1 %d %d 0 0 %s %s\n" % (cz, cy, j(rng.choice(cand[(9, cz)])), j(rng.choice(cand[(5, cy)]))))
    a = codes_file("X", L, "a3x"); b = codes_file("Q", [l.replace(" 0 0 ", " ", 1) for l in L], "a3q")
    print("A3 the C pair test (9,5) against appendix_a_5_the_component_pair_sieve_kernel on 5,000 seeded pairs: equal %s; codes %s" % (a == b, {k: a.count(k) for k in sorted(set(a))}), flush=True)
    # B
    S4 = open(os.path.join(HERE, "data", "appendix_a_5_the_component_pair_sieve.out.txt")).read()
    want = {}
    for lab, pat in ((5, r"pair \(\s*5,\s*7\) setting U"), (9, r"pair \(\s*7,\s*9\) setting U")):
        line = [l for l in S4.splitlines() if re.match(pat, l)][0]
        want[lab] = [int(x) for x in re.findall(r"chi\([01],[01]\) (\d+) of", line)]
    lists = {}; got = {5: [], 9: []}
    for lab, (qq, ff) in ((5, (5, 1)), (9, (3, 2))):
        for c7, cy in product((0, 1), (0, 1)):
            fo = W("t9s2_surv_7_%d_U_%d%d.txt" % (lab, c7, cy))
            run([PK, "P", "7", "1", str(qq), str(ff), str(c7), str(cy), "0", "0", W("single_reps_7_chi%d.txt" % c7),
                 W("single_cand_%d_chi%d.txt" % (lab, cy)), fo, "1000000000"])
            S = rd(fo); got[lab].append(len(S))
            for t in S: lists.setdefault((lab, c7, cy, t[0]), []).append(t[1:])
    print("B full survivor lists: (7,5) %s against Proposition A.5.5(ii) %s: %s; (7,9) %s against %s: %s" % (got[5], want[5], got[5] == want[5], got[9], want[9], got[9] == want[9]), flush=True)
    # A2
    s10 = open(os.path.join(HERE, "data", "appendix_a_5_three_odd_components_at_a_2.out.txt")).read()
    XY = {(cX, cY): [(reps[(11, cX)][t[0]], t[1:]) for t in rd(W("cp_surv_11_7_U_%d%d.txt" % (cX, cY)))] for cX in (0, 1) for cY in (0, 1)}
    PE = {3: (3, 1), 5: (5, 1)}; a2 = []; cands_a2 = {}
    for Z in (3, 5):
        for cX, cY, cZ in product((0, 1), (0, 1), (0, 1)):
            m = re.search(r"Z %d chi\(11:%d, 7:%d, %d:%d\): candidates (\d+), passing the three pairs (\d+), odd-triple codes (\{[^}]*\})" % (Z, cX, cY, Z, cZ), s10)
            C = [(x, y, z) for x, y in XY[(cX, cY)] for z in cand[(Z, cZ)]]; cands_a2[(Z, cX, cY, cZ)] = C
            if not m: continue
            u = codes_file("X", ["11 1 %d 1 %d %d 0 0 %s %s\n" % (Z, cX, cZ, j(x), j(z)) for x, y, z in C], "a2u")
            v = codes_file("X", ["7 1 %d 1 %d %d 0 0 %s %s\n" % (Z, cY, cZ, j(y), j(z)) for x, y, z in C], "a2v")
            kept = [t for t, c1, c2 in zip(C, u, v) if c1 == 0 and c2 == 0]
            k = codes_file("T", ["%s %s %s\n" % (j(x), j(y), j(z)) for x, y, z in kept], "a2t", ("11", "1", "7", "1", str(Z), "1", str(cX), str(cY), str(cZ)))
            mine = {c: k.count(c) for c in sorted(set(k))}; theirs = eval(m.group(3))
            a2.append(mine == theirs and len(kept) == int(m.group(2)) and len(C) == int(m.group(1)))
    print("A2 the C odd triple against the printed counts of appendix_a_5_three_odd_components_at_a_2.py: %d lines compared, all equal: %s" % (len(a2), all(a2)), flush=True)
    # A1
    samp = []
    for _ in range(1000):
        c7, c5, c9 = rng.randrange(2), rng.randrange(2), rng.randrange(2)
        samp.append((7, 1, 5, 1, 3, 2, c7, c5, c9, rng.choice(reps[(7, c7)]), rng.choice(cand[(5, c5)]), rng.choice(cand[(9, c9)])))
    for Z in (3, 5):
        keys = sorted(cands_a2)
        for _ in range(500):
            kz = rng.choice([kk for kk in keys if kk[0] == Z]); x, y, z = rng.choice(cands_a2[kz])
            samp.append((11, 1, 7, 1, Z, 1, kz[1], kz[2], kz[3], x, y, z))
    groups = {}
    for i, s in enumerate(samp): groups.setdefault(s[:9], []).append(i)
    cc = [None] * len(samp)
    for key, idx in groups.items():
        out = codes_file("T", ["%s %s %s\n" % (j(samp[i][9]), j(samp[i][10]), j(samp[i][11])) for i in idx], "a1", tuple(map(str, key)))
        for i, c in zip(idx, out): cc[i] = c
    with Pool(3) as pool: py = pool.map(ex, samp, chunksize=8)
    a1 = (py == cc)
    print("A1 the C odd triple against the exact method, triple by triple: %d compared, equal %s; codes %s" % (len(py), a1, {k: py.count(k) for k in sorted(set(py))}), flush=True)
    # C
    jobs = []
    for c7, c5, c9 in product((0, 1), (0, 1), (0, 1)):
        for ri, r in enumerate(reps[(7, c7)]):
            Y = lists.get((5, c7, c5, ri), []); Z = lists.get((9, c7, c9, ri), [])
            if Y and Z: jobs.append((c7, c5, c9, ri, r, Y, Z))
    est = sum(len(J[5]) * len(J[6]) for J in jobs); stride = max(1, est // 30000)
    print("C jobs %d, pairs (y, z) %d, sample stride %d" % (len(jobs), est, stride), flush=True)

    def job(J):
        c7, c5, c9, ri, r, Y, Z = J; tag = "%d%d%d_%d" % (c7, c5, c9, ri)
        fr, fy, fz = [os.path.join(TMP, "%s_%s.txt" % (n, tag)) for n in ("r", "y", "z")]
        fs, fa = os.path.join(TMP, "surv_%s.txt" % tag), os.path.join(TMP, "samp_%s.txt" % tag)
        open(fr, "w").write(j(r) + "\n"); open(fy, "w").write("".join(j(t) + "\n" for t in Y)); open(fz, "w").write("".join(j(t) + "\n" for t in Z))
        o = run([OK3, "J", "7", "1", "5", "1", "3", "2", str(c7), str(c5), str(c9), fr, fy, fz, str(stride), fs, fa])
        d = dict(zip(o.split()[1::2], map(int, o.split()[2::2])))
        sv = [tuple(map(int, l.split())) for l in open(fs)]; sa = [tuple(map(int, l.split())) for l in open(fa)]
        for f in (fr, fy, fz, fs, fa): os.remove(f)
        return J[:5], d, sv, sa
    res = []
    with ThreadPoolExecutor(3) as tp:
        for k, out in enumerate(tp.map(job, jobs)):
            res.append(out)
            if k % 10 == 9: print("   %d of %d jobs, %.0f s" % (k + 1, len(jobs), time.time() - t0), flush=True)
    tot = {}; survivors = []; samples = []
    for (c7, c5, c9, ri, r), d, sv, sa in res:
        kk = (c7, c5, c9); t = tot.setdefault(kk, [0, 0, 0, 0, 0, 0])
        for i, key in enumerate(("total", "pairpass", "codes1", "codes2", "codes5", "survive")): t[i] += d[key]
        survivors += [(c7, c5, c9, r, s[:6], s[6:]) for s in sv]; samples += [(c7, c5, c9, r, s[1:7], s[7:], s[0]) for s in sa]
    for kk in sorted(tot):
        t = tot[kk]; print("C chi(7:%d, 5:%d, 9:%d): pairs %d, passing (9,5) %d, codes 1 %d, 2 %d, 5 %d, survive %d" % (kk + tuple(t)), flush=True)
    # D
    args = [(7, 1, 5, 1, 3, 2, c7, c5, c9, r, y, z) for c7, c5, c9, r, y, z in survivors] + \
           [(7, 1, 5, 1, 3, 2, c7, c5, c9, r, y, z) for c7, c5, c9, r, y, z, c in samples]
    with Pool(3) as pool: py = pool.map(ex, args, chunksize=16)
    ns = len(survivors); okS = all(c == 0 for c in py[:ns]); okA = all(c == s[6] for c, s in zip(py[ns:], samples))
    print("D the exact method on the %d survivors (all 0: %s) and the %d sampled triples (codes equal: %s); sampled codes %s" % (ns, okS, len(samples), okA, {k: py[ns:].count(k) for k in sorted(set(py[ns:]))}), flush=True)
    U = sum(t[5] for t in tot.values())
    print("triple (5,7,9) at a = 2: TOTAL U %d (exact survivors %d) | controls A3 %s B %s A2 %s (%d lines) A1 %s | method agreement %s | %.0f s" %
          (U, sum(1 for c in py[:ns] if c == 0), a == b, got[5] == want[5] and got[9] == want[9], all(a2), len(a2), a1, okS and okA, time.time() - t0))


if __name__ == "__main__":
    main()
