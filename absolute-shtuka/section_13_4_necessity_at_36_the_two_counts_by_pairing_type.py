"""section_13_4_necessity_at_36_the_two_counts_by_pairing_type.py -- the two counts in the proof of Theorem 9 (36 vectors t in case (a),
18 in case (d)) by the pairing type of the equal values (24 December 2026).

Builds on Theorem 9 (the paragraph "Necessity at 36 is an equation in sixth roots of unity", subsection 13.4), whose
proof called both counts "finite checks over 90 and 36
arrangements".

Pinned, all exact:
  - a vector t of type 222 pairs the six places by equal values; the fifteen pairings are EEE (2), AEE (3), AAA (1),
    DDE (6) and ADD (3), by the distances 1, 3, 2 of the pairs (E edge, A axis, D distance two);
  - the six adjacent sums t_k + t_(k+1) take each value of Z/3 twice exactly for the pairings EEE, AAA and ADD, for all
    six assignments of the values to the pairs, and never for AEE and DDE: 12 + 6 + 18 = 36 vectors;
  - with distinct values on the three odd places (case (d)) every pair joins an odd and an even place, so the pairing
    is EEE, AEE or AAA, and the condition leaves 12 + 6 = 18 vectors; the same for the even places.
READING, open (may or may not be physics in terms of our current understanding): none.
"""
import sys, itertools, collections
sys.dont_write_bytecode = True


def ptype(t):
    pos = collections.defaultdict(list)
    for k in range(6):
        pos[t[k]].append(k)
    out = []
    for v in pos.values():
        d = (v[1] - v[0]) % 6
        out.append({1: 'E', 5: 'E', 3: 'A', 2: 'D', 4: 'D'}[d])
    return ''.join(sorted(out))


def good(t):
    c = collections.Counter((t[k] + t[(k + 1) % 6]) % 3 for k in range(6))
    return all(c[v] == 2 for v in range(3))


def main():
    vecs = [t for t in itertools.product(range(3), repeat=6) if all(t.count(v) == 2 for v in range(3))]
    ok = len(vecs) == 90
    pairings = collections.Counter(ptype(t) for t in vecs)
    ok &= pairings == {'EEE': 12, 'AEE': 18, 'AAA': 6, 'DDE': 36, 'ADD': 18}      # 6 assignments per pairing
    g = collections.Counter((ptype(t), good(t)) for t in vecs)
    ok &= g == {('EEE', True): 12, ('AAA', True): 6, ('ADD', True): 18, ('AEE', False): 18, ('DDE', False): 36}
    d_odd = [t for t in vecs if len({t[0], t[2], t[4]}) == 3]
    gd = collections.Counter((ptype(t), good(t)) for t in d_odd)
    ok &= gd == {('EEE', True): 12, ('AAA', True): 6, ('AEE', False): 18}
    print("type-222 vectors: %d; by pairing (6 assignments each): %s" % (len(vecs), dict(pairings)))
    print("(pairing, six sums take each value twice): %s" % dict(g))
    print("distinct values on the odd places: %s" % dict(gd))
    print("counts: case (a) %d, case (d) %d" % (sum(good(t) for t in vecs), sum(good(t) for t in d_odd)))
    ok &= sum(good(t) for t in vecs) == 36 and sum(good(t) for t in d_odd) == 18
    print("all checks passed" if ok else "SOME CHECK FAILED")
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
