"""section_13_4_proposition_13_4_17_the_eight_scalings_in_closed_form.py -- the action of each of the eight units modulo 20 on the
pair (j, S) of Lemma 13.4.5(i), checked in closed form on every tuple (24 December 2026; written
after section_13_4_proposition_13_4_17_the_scalings_of_the_momenta.py, whose table labels each unit by the
label of most pairs and so, for u = 3 and 7, checks the form (j + 1, -S') on 3,840 of the 4,096 pairs and leaves the
256 pairs with S' = S to the hand proof; this program checks every pair).

Builds on section_13_4_rules_13_4_6_to_13_4_9_the_closing_rules_in_the_original_momenta.py in this folder (the dictionary of Lemma 13.4.5(i) at 20).

Pinned, all exact, on all 262,144 tuples m of units modulo 20 and each unit u:
  - the pair of u m is (j + d_u, eps_u t_u(j) S), where d_u = 1 exactly when u = +-2 (mod 5), eps_u = -1 exactly
    when u = 3 (mod 4), and t_u(j)_k = q_(k-1) q_(k+1) when u = +-2 (mod 5) and 1 otherwise, with q_k = -1 at the
    places of class 1 (m_k = +-2 mod 5) and +1 elsewhere: 0 exceptions for each of the eight units.
READING, open (may or may not be physics in terms of our current understanding): none; these are statements about a
finite group action.
"""
import sys, os, itertools
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import section_13_4_rules_13_4_6_to_13_4_9_the_closing_rules_in_the_original_momenta as C

N = 20


def predicted(j, S, u):
    d = 1 if u % 5 in (2, 3) else 0
    eps = -1 if u % 4 == 3 else 1
    q = [(-1) ** j[k] for k in range(6)]
    t = [q[(k - 1) % 6] * q[(k + 1) % 6] if d else 1 for k in range(6)]
    return tuple((x + d) % 2 for x in j), tuple(eps * t[k] * S[k] for k in range(6))


def main():
    out = []
    ok = True
    U = C.units(N)
    ok &= U == [1, 3, 7, 9, 11, 13, 17, 19]
    tuples = list(itertools.product(U, repeat=6))
    ok &= len(tuples) == 262144
    pair = {m: C.dictionary(m, N) for m in tuples}
    for u in U:
        bad = 0
        for m in tuples:
            j, S = pair[m]
            if pair[tuple((u * x) % N for x in m)] != predicted(j, S, u):
                bad += 1
        out.append("u = %2d (%d mod 5, %d mod 4): the pair of u m is (j + %d, %s S): exceptions on all 262,144 tuples: %d"
                   % (u, u % 5, u % 4, 1 if u % 5 in (2, 3) else 0,
                      ('-' if u % 4 == 3 else '') + ("q_(k-1) q_(k+1)" if u % 5 in (2, 3) else '1'), bad))
        ok &= bad == 0
    out.append("")
    out.append("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
    print('\n'.join(out))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
