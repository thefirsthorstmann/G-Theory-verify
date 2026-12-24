#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Checks Proposition A.5.6(ii) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Proposition A.5.6(ii): no six-tuple of unit momenta closes at 540, 660, 780 and 1260; the controls give
720, 304 and 224 closing six-tuples at 36, 52 and 84, equal as sets to those of Proposition A.5.6(i) with m2 < N/2.

The method. The program decides every six-tuple (1, m2, ..., m6) with m2 < N/2 at 540, 660, 780 and 1260, in that order,
by appendix_a_5_every_word_with_m2_below_half_kernel, and each survivor exactly by closes_exactly of
appendix_a_5_every_word_at_143_and_182.py. At every start the controls run first: 36, 52 and 84 must give 720, 304 and
224 closing six-tuples, equal as sets to the closing six-tuples with first entry 1 and m2 < N/2 in
data/closing_words/closing_words_at_NNN.txt. A level is done when work/level_<N>_done.txt holds its line; a new start skips
the levels done and continues the others from work/progress_level_<N>.txt. The count of six-tuples at each level is asserted
to be (phi(N)/2) phi(N)^4. The program appends to the output file a START line with the time and threads, one CONTROL line
per control, one TARGET line per level with the time, and a last line with the verdicts.
    python3 -B appendix_a_5_every_word_at_540_660_780_and_1260.py THREADS OUTPUT

The program asserts the count of six-tuples at each level and stops before the levels if a control fails; the verdicts
are written, not asserted. Runtime of the recorded run with 15 threads: 540 in 342 seconds; 1260 in 5,207 seconds in its
last start, after earlier starts that were interrupted.
"""
import os, subprocess, sys, time
from sympy import cyclotomic_poly, Poly, symbols, totient
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.makedirs(os.path.join(HERE, "work"), exist_ok=True)
from appendix_a_5_every_word_at_143_and_182 import prime_and_root, closes_exactly
K = os.path.join(HERE, "appendix_a_5_every_word_with_m2_below_half_kernel")
LISTS = os.path.join(HERE, "data", "closing_words")
W = os.path.join(HERE, "work")
LEVELS = (540, 660, 780, 1260)


def stamp(): return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def expected(N):
    Ws = [tuple(map(int, l.split())) for l in open(os.path.join(LISTS, "closing_words_at_%03d.txt" % N)) if l.strip()]
    return {w for w in Ws if w[0] == 1 and w[1] < N / 2}


def run(N, threads, progress):
    x = symbols('x')
    l, g = prime_and_root(4 * N)
    sf = os.path.join(W, "survivors_m2_below_half_%d.txt" % N)
    t0 = time.time()
    info = subprocess.run([K, str(N), str(threads), str(l), str(g), sf, progress], capture_output=True, text=True, check=True).stdout.strip()
    words = int(info.split(" words ")[1].split()[0]); phi = int(totient(N))
    assert words == (phi // 2) * phi ** 4, (N, words)
    surv = [tuple(map(int, line.split())) for line in open(sf)]
    cyc = [int(c) for c in Poly(cyclotomic_poly(4 * N, x), x).all_coeffs()]
    closing = {m for m in surv if closes_exactly(N, m, cyc)[0]}
    os.remove(sf)
    return info, closing, len(surv), time.time() - t0


def main(threads, outpath):
    with open(outpath, "a") as out:
        out.write("START %s threads %d\n" % (stamp(), threads)); out.flush()
        ok = True
        for N in (36, 52, 84):
            p = os.path.join(W, "progress_control_%d.txt" % N)
            if os.path.exists(p): os.remove(p)
            info, closing, ns, dt = run(N, threads, p); want = expected(N); eq = closing == want; ok &= eq
            os.remove(p)
            out.write("CONTROL %s; closing %d, list %d, equal as sets %s; %.1f s\n" % (info, len(closing), len(want), eq, dt)); out.flush()
        if not ok:
            out.write("CONTROLS FAILED %s; stopping\n" % stamp()); return
        results = {}
        for N in LEVELS:
            donef = os.path.join(W, "level_%d_done.txt" % N)
            if os.path.exists(donef):
                results[N] = open(donef).read().strip(); continue
            info, closing, ns, dt = run(N, threads, os.path.join(W, "progress_level_%d.txt" % N))
            line = "TARGET %s; survivors %d; closing %d; first %s; %.1f s this start; %s" % (info, ns, len(closing), sorted(closing)[:3], dt, stamp())
            out.write(line + "\n"); out.flush()
            with open(donef, "w") as f: f.write(line + "\n"); f.flush(); os.fsync(f.fileno())
            results[N] = line
        out.write("Proposition A.5.6(ii): controls hold as sets %s | %s\n" % (ok, " | ".join(
            "%d closing %s" % (N, results[N].split("; closing ")[1].split(";")[0]) for N in LEVELS)))


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2])
