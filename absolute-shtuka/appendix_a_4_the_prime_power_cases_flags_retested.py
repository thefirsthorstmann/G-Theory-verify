"""Checks Table A.3 (the columns Q, (a'), (b') and (c')), used in the proof of Proposition A.4.3 of C. Horstmann, "The
Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Let p be an odd prime with p^e dividing the level exactly, e >= 2, and q = p^(e-1). For a lift mu~ modulo
p^e of a bad six-tuple mu modulo q (Definition A.3.3) and w(s) = s.mu~ mod p^e, condition Q of Lemma A.4.2(iii) asks
that for every c != 0 (mod q) the p sub-classes c + qk, k modulo p, are all occupied or none holds exactly one sign
vector. Table A.3 gives, at p^e = 9, 27, 81, 25, 125, 49, 121, 169, 289, 361, 529, 841 and 961, the bad normal forms
modulo p^(e-1), their lifts, the lifts that satisfy Q, and the number of these admitting each case (a'), (b') and (c')
of Lemma A.4.2(ii) by occupancy alone; the rows from 121 to 961 enter the proof of Proposition A.4.3.

The method. The program runs the kernel appendix_a_4_the_prime_power_cases_kernel.c, compiled beside it as
appendix_a_4_the_prime_power_cases_kernel (the compile line is in its opening comment), at each p^e of Table A.3, and
recounts in pure Python, for every passing lift the kernel writes, condition Q and the admissibility of (a'), (b') and
(c') by occupancy (Lemma A.4.2(iii); with n0[k] the size of the sub-class qk of the class of 0, case (a') needs n0[k] >=
1 for every k != 0; case (c') needs n0[k] != 1 for every k != 0; case (b') needs that the squares and the non-squares
modulo p do not both hold an empty sub-class, and that a coset holding an empty sub-class holds no sub-class of one sign
vector.); it compares the passing counts with Table A.3. Positive control: every closing six-tuple at 9, 18 and 36 (mu =
m mod 9 scaled to mu_1 = 1) satisfies Q and admits the case its kappa requires: (b') when 3 divides the squarefree part
of kappa (T_N then lies outside K), (a') or (c') otherwise; the values of kappa are computed exactly with the functions
of appendix_a_3_library_the_closing_six_tuples_of_table_a_1_expanded_and_tested_exactly.py. The passing lifts are
written to work/, which the program creates; the closing six-tuples read by the control are in
data/appendix_a_3_the_closing_six_tuples_of_table_a_1_and_hash_tables/.

Usage: python3 appendix_a_4_the_prime_power_cases_flags_retested.py. One line per modulus, AGREE or DIFFER, the
control's lines, and two last lines HOLDS or FAILS; exit status 0 when everything holds and 1 otherwise. The kernel is
single-threaded: the rows from 9 to 289 take about 6 minutes, and the rows from 361 to 961 take more than an hour;
appendix_a_4_the_prime_power_cases_flags_retested_at_the_remaining_moduli.py computes those with the threaded kernel.
"""
import itertools
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from appendix_a_3_library_the_closing_six_tuples_of_table_a_1_expanded_and_tested_exactly import reduction_table, kappa_exact

TABLE = {(3, 2): 243, (3, 3): 2881, (3, 4): 5, (5, 2): 12293, (5, 3): 24, (7, 2): 3361, (11, 2): 116, (13, 2): 79,
         (17, 2): 54, (19, 2): 62, (23, 2): 46, (29, 2): 10, (31, 2): 5}
SIGNS = list(itertools.product((1, -1), repeat=6))


def flags(mu, p, e):
    q1, q = p ** (e - 1), p ** e
    n = {}
    for s in SIGNS:
        r = sum(a * b for a, b in zip(s, mu)) % q
        n[r] = n.get(r, 0) + 1
    okq = all(all(n.get(c + q1 * k, 0) for k in range(p)) or not any(n.get(c + q1 * k, 0) == 1 for k in range(p))
              for c in range(1, q1))
    sq = {(x * x) % p for x in range(1, p)}
    n0 = [n.get(q1 * k, 0) for k in range(p)]
    a = all(n0[k] for k in range(1, p))
    c = all(n0[k] != 1 for k in range(1, p))
    cos = [[k for k in range(1, p) if (k in sq) == f] for f in (False, True)]
    emp = [any(n0[k] == 0 for k in cs) for cs in cos]
    b = not all(emp) and all(not em or all(n0[k] != 1 for k in cs) for em, cs in zip(emp, cos))
    return okq, a, b, c


def squarefree_part(k):
    d = 1
    for q, v in __import__("sympy").factorint(k).items():
        if v % 2:
            d *= q
    return d


def main():
    os.makedirs(os.path.join(HERE, "work"), exist_ok=True)
    ok = True
    for (p, e), want in TABLE.items():
        out = os.path.join(HERE, "work", f"prime_power_passing_{p}_{e}.txt")
        res = subprocess.run([os.path.join(HERE, "appendix_a_4_the_prime_power_cases_kernel"), str(p), str(e), out],
                             capture_output=True, text=True, check=True)
        lines = [list(map(int, l.split())) for l in open(out)]
        agree = len(lines) == want
        tally = [0, 0, 0, 0]
        for row in lines:
            okq, a, b, c = flags(row[:6], p, e)
            agree &= okq and (a, b, c) == tuple(bool(x) for x in row[6:])
            tally = [tally[0] + a, tally[1] + b, tally[2] + c, tally[3] + (a or b or c)]
        ok &= agree
        print(f"{res.stdout.strip()} | checker: passing {len(lines)} (table {want}), a' {tally[0]} b' {tally[1]} "
              f"c' {tally[2]} any {tally[3]}: {'AGREE' if agree else 'DIFFER'}", flush=True)
    c11 = True
    for N in (9, 18, 36):
        words = [tuple(map(int, l.split())) for l in open(os.path.join(HERE, "data", "appendix_a_3_the_closing_six_tuples_of_table_a_1_and_hash_tables", f"closing_words_at_{N:03d}.txt"))]
        ks = kappa_exact(words, N, reduction_table(4 * N)[0])
        seen = {}
        for m, k in zip(words, ks):
            u = pow(m[0], -1, 9)
            okq, a, b, c = flags(tuple((u * x) % 9 for x in m), 3, 2)
            need_b = squarefree_part(k) % 3 == 0 if k else False
            good = okq and (b if need_b else (a or c))
            c11 &= good
            seen[(k, need_b, a, b, c)] = seen.get((k, need_b, a, b, c), 0) + 1
        print(f"Table A.3, positive control at {N}: (kappa, needs b', a', b', c'): count {seen}")
    print("Table A.3, positive control at 9, 18 and 36:", "HOLDS" if c11 else "FAILS")
    print("Table A.3, the columns Q, (a'), (b') and (c'):", "HOLDS" if (ok and c11) else "FAILS")
    return 0 if (ok and c11) else 1


if __name__ == "__main__":
    sys.exit(main())
