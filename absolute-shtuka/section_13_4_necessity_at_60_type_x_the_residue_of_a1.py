"""section_13_4_necessity_at_60_type_x_the_residue_of_a1.py -- the residue of A(1) modulo 4 at level 60, type X, Ps = +1, in closed form,
and the rows of the nine real rows that it removes (24 December 2026).

Builds on the paragraph "Necessity at 60 is read from one class function on Z/5" of subsection 13.4:
Lemma 60.4 (A(1) = R_(2,1) - R_(0,2) for Ps = +1), Lemma 60.6 (s_R forced),
and Lemma 60.9; the class sums are imported from section_13_4_necessity_at_84_and_60_the_lemmas_that_replace_the_tables.py.

Pinned, all exact:
  - the six terms of A(1) multiply to (-1)^(1 + E(R)) s_x1 s_x2 on every sign vector with Ps = +1 and s_R at the value
    of Lemma 60.6, at the three placements D = {2,6}, {3,4}, {3,5} (z = 1); so A(1) = 1 - (-1)^E(R) s_x1 s_x2 (mod 4);
  - on the nine real rows the branch Q sqrt5 needs N = 5 A(0) (Lemma 60.7) and the rational branch needs
    N - A(0) = 4 A(1); with the residue of A(1), the two conditions remove seven rows using N and A(0) alone; D = {3,4}
    ++-++- closes, and D = {3,4} +++-+- is decided by the value A(1) = -4 (it needs 0).
Revised 24 December, after its first run in this folder: the first version tested the rational branch only on the
rows that Lemma N.12 places there (its output: two rows kept, one closing); this version tests both forms on every
real row, so that the branch of N.12 is not needed. Both versions' hashes are in SHA256.txt.
The first trial run chose the branch of a row by N modulo 5 instead of by L_1 + L_2 (Lemma
N.12), and so printed no verdict for three rational rows; corrected before any statement was drawn from it.
READING, open (may or may not be physics in terms of our current understanding): none.
"""
import sys, os, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import section_13_4_necessity_at_84_and_60_the_lemmas_that_replace_the_tables as L


def main():
    ok = True; out = []
    z = 0
    nrows = 0; kept = 0; closing = 0
    for D in ((1, 5), (2, 3), (2, 4)):
        R = [k for k in range(6) if k != z and k not in D]
        bp = tuple(7 if k == z else (13 if k in D else 1) for k in range(6))
        x1, x2 = D
        EDR = sum(L.adj(x, y) for x in D for y in R)
        sRf = (-1) ** (int(L.adj(x1, x2)) + EDR)
        ER = L.E(R)
        for s in L.SIGNS:
            if L.prod(s) != 1 or L.prod(s[k] for k in R) != sRf:
                continue
            nrows += 1
            A, T = L.A60(bp, s)
            p = L.prod(T[1])
            ok &= len(T[1]) == 6 and p == (-1) ** (1 + ER) * s[x1] * s[x2]
            ok &= (A[1] - (1 - (-1) ** ER * s[x1] * s[x2])) % 4 == 0
            if A[1] == A[4] and A[2] == A[3]:
                Nn = L.N60(s)
                res = 1 - (-1) ** ER * s[x1] * s[x2]
                # the branch Q sqrt5 needs N = 5 A(0) (Lemma 60.7); the rational branch needs N - A(0) = 4 A(1),
                # first modulo 16 through the residue of A(1) (this lemma), then exactly
                r5 = Nn == 5 * A[0]
                q = Nn - A[0]
                resok = q % 4 == 0 and (q // 4 - res) % 4 == 0
                rat = resok and q == 4 * A[1]
                cl = A[1] == A[2] or A[1] + A[2] == 2 * A[0]
                ok &= cl == (r5 or rat)
                if r5 or rat:
                    verdict = 'closes'
                    closing += 1
                elif resok:
                    verdict = 'decided by the value A(1) = %d (needs %d)' % (A[1], q // 4)
                    kept += 1
                else:
                    verdict = 'removed by Lemmas 60.7 and 60.12 (5A(0) = %d; (N - A(0))/4 = %s, A(1) = %d mod 4)' % (
                        5 * A[0], q // 4 if q % 4 == 0 else '%d/4' % q, res % 4)
                out.append("  D = {%d,%d} %s: N = %d, A(0) = %d; %s" % (x1 + 1, x2 + 1, L.sv(s), Nn, A[0], verdict))
    ok &= nrows == 3 * 16 and kept == 1 and closing == 1
    out.insert(0, "the product of the six terms of A(1) and the residue of A(1) mod 4 on all %d sign vectors with Ps = +1"
                  " and s_R forced (three placements): as stated" % nrows)
    out.append("all checks passed" if ok else "SOME CHECK FAILED")
    print('\n'.join(out))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
