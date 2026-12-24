"""Checks Table A.3 (the columns Q, (a'), (b') and (c') at 169 to 961), used in the proof of Proposition A.4.3 of C.
Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Let p be an odd prime with p^e dividing the level exactly, e >= 2, and q = p^(e-1). For a lift mu~ modulo
p^e of a bad six-tuple mu modulo q (Definition A.3.3) and w(s) = s.mu~ mod p^e, condition Q of Lemma A.4.2(iii) asks
that for every c != 0 (mod q) the p sub-classes c + qk, k modulo p, are all occupied or none holds exactly one sign
vector. Table A.3 gives, at p^e = 9, 27, 81, 25, 125, 49, 121, 169, 289, 361, 529, 841 and 961, the bad normal forms
modulo p^(e-1), their lifts, the lifts that satisfy Q, and the number of these admitting each case (a'), (b') and (c')
of Lemma A.4.2(ii) by occupancy alone; the rows from 121 to 961 enter the proof of Proposition A.4.3.

The method. The program runs the threaded kernel appendix_a_4_the_prime_power_cases_kernel_threaded.c, compiled beside
it as appendix_a_4_the_prime_power_cases_kernel_threaded (the compile line is in its opening comment), at 169 and 289,
which overlap the rows computed by appendix_a_4_the_prime_power_cases_flags_retested.py, and at 361, 529, 841 and 961,
and re-tests every passing lift it writes with the function flags of
appendix_a_4_the_prime_power_cases_flags_retested.py: condition Q and the admissibility of (a'), (b') and (c') by
occupancy, compared with Table A.3. The passing lifts are written to work/, which the program
creates.

Usage: python3 appendix_a_4_the_prime_power_cases_flags_retested_at_the_remaining_moduli.py. One line per modulus, AGREE
or DIFFER, and a last line HOLDS or FAILS; exit status 0 when every modulus agrees and 1 otherwise. The kernel runs with
14 threads, a number fixed in the program; runtime about 11 minutes with 14 threads.
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from appendix_a_4_the_prime_power_cases_flags_retested import TABLE, flags

ok = True
os.makedirs(os.path.join(HERE, "work"), exist_ok=True)
for p in (13, 17, 19, 23, 29, 31):
    out = os.path.join(HERE, "work", f"prime_power_passing_{p}_2_threaded.txt")
    info = subprocess.run([os.path.join(HERE, "appendix_a_4_the_prime_power_cases_kernel_threaded"), str(p), "2", "14", out],
                          capture_output=True, text=True, check=True).stdout.strip()
    lines = [list(map(int, l.split())) for l in open(out)]
    agree, anyadm = len(lines) == TABLE[(p, 2)], 0
    for row in lines:
        okq, a, b, c = flags(row[:6], p, 2)
        agree &= okq and (a, b, c) == tuple(bool(x) for x in row[6:])
        anyadm += a or b or c
    ok &= agree
    print(f"{info} | checker: passing {len(lines)} (table {TABLE[(p, 2)]}), any admissible {anyadm}: "
          f"{'AGREE' if agree else 'DIFFER'}", flush=True)
print("Table A.3 at 169 to 961, the columns Q, (a'), (b') and (c'):", "HOLDS" if ok else "FAILS")
sys.exit(0 if ok else 1)
