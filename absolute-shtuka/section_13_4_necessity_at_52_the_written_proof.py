"""section_13_4_necessity_at_52_the_written_proof.py -- level 52 (p = 13): the written proof of Theorem N.10 through Lemma N.12 (Proposition N.13).

Written 24 December 2026.  Run: python3 section_13_4_necessity_at_52_the_written_proof.py > outputs/section_13_4_necessity_at_52_the_written_proof.out.txt
Builds on section_13_4_library_the_hexagon_form_of_the_two_axis_class_sums.py (class sums M(c), called N(c) there) and on the class lists of Theorem N.10, written by
values.  For tails I and Gc the product of alpha is +1, so a complement carries the same
parity l (Lemma N.3), and each class list is read through its small sets (the primes dropped).  b_v is the bit of
alpha at the place of the value v, a_v = (-1)^(b_v), [uw] = 1 when the values u, w sit on adjacent places.

Pinned, all exact:
  - the six class parities are L_c = n_c(b) + e_c with
        n_1 = b1+b3+b4, n_2 = b4+b5, n_3 = b1+b2+b4+b5+b6, n_4 = b2+b3+b4+b5+b6, n_5 = b4+b6, n_6 = b1+b3+b5+b6,
        e_1 = [13]+[15]+[36]+[45]+[56], e_2 = [12]+[14]+[23], e_3 = [12]+[13]+[26]+[35]+[36]+[45]+[56],
        e_4 = [12]+[13]+[15]+[23]+[24], e_5 = [12]+[13]+[14]+[15]+[25]+[26]+[34]+[35],
        e_6 = [12]+[14]+[16]+[24]+[25]+[34];  class 0 has n_0 = 0 and e_0 = 0;
    checked against the direct parities on all 720 placements and all 32 sign data of product +1;
  - the 6 x 6 matrix of the n_c has rank 5 over F2, kernel {0, (1,1,1,0,0,0)} and one row relation
    n_2+n_3+n_4+n_5+n_6 = 0; N b = r is solvable iff r2+r3+r4+r5+r6 = 0, and then exactly
        b4 = r1+r2+r5+r6, b5 = r1+r5+r6, b6 = r1+r2+r6, b1+b3 = r2+r5+r6, b2+b3 = r1+r2+r3+r5
    (checked on all 64 right-hand sides);
  - sum_{c=1..6} e_c = [13] on every placement (the pairs lying in an odd number of the thirty small sets are
    {1,2}, {1,4}, {1,5}, {1,6}, and the value 1 has two neighbours);
  - with eps = e2+e3+e4+e5+e6: tail I forces nu = (-1)^eps, tail Gc forces y = 1 (mod 4) iff eps = 1; at every
    placement the Gc candidate is the I candidate with every sign reversed, and the odd-place check succeeds for
    both or for neither;
  - the n_c send the all-ones vector to [chi(c) = 1] = (1,0,1,1,0,0), the difference of the Gc and I right-hand sides;
  - class 0: the I candidate has a_4 = s_13 and the Gc candidate a_4 = -s_13 (both solutions of the linear system,
    all 720 placements), so class 0 holds for the I candidate iff e1+e3+e4 = 0 and always holds for the Gc candidate;
  - the table of the fourteen orbit representatives: 11 carry one candidate per tail, 3 carry none; of the 22
    candidates, I: 4 fail class 0, 4 fail a nonzero class, 3 close; Gc: 7 fail a nonzero class, 4 close;
  - consistency (not part of the proof): the candidates are exactly the sign data whose class sums agree with an
    admissible pattern modulo 4, and the closing data are exactly those found from the full class sums; the closing
    counts are 84 pairs (336 words) for I and 144 pairs (576 words) for Gc, as in Table 7.1.
"""
import sys, os, itertools, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from section_13_4_library_the_hexagon_form_of_the_two_axis_class_sums import ALPHAS, SIG, X6, E, val, classsums, placement_orbits, chi, pattern

p = 13
FULL = frozenset(range(1, 7))
def C(*v): return frozenset(v)
def comp(sv): return FULL - sv
LIST = {
    0: [C(4), C(1, 3), comp(C(4)), comp(C(1, 3))],
    1: [C(4, 6), C(1, 3, 6), C(1, 4, 5), comp(C(5, 6)), comp(C(1, 4, 6))],
    2: [C(3), C(1, 2), comp(C(5)), comp(C(1, 4)), comp(C(2, 3))],
    3: [C(3, 6), C(4, 5), C(1, 2, 6), C(1, 3, 5), comp(C(1, 5, 6))],
    4: [C(2), comp(C(6)), comp(C(1, 5)), comp(C(2, 4)), comp(C(1, 2, 3))],
    5: [comp(frozenset()), C(2, 6), C(3, 5), C(1, 2, 5), C(1, 3, 4)],
    6: [C(1), comp(C(1, 6)), comp(C(2, 5)), comp(C(3, 4)), comp(C(1, 2, 4))],
}
SMALL = {
    0: [C(4), C(1, 3), C(4), C(1, 3)],
    1: [C(4, 6), C(1, 3, 6), C(1, 4, 5), C(5, 6), C(1, 4, 6)],
    2: [C(3), C(1, 2), C(5), C(1, 4), C(2, 3)],
    3: [C(3, 6), C(4, 5), C(1, 2, 6), C(1, 3, 5), C(1, 5, 6)],
    4: [C(2), C(6), C(1, 5), C(2, 4), C(1, 2, 3)],
    5: [frozenset(), C(2, 6), C(3, 5), C(1, 2, 5), C(1, 3, 4)],
    6: [C(1), C(1, 6), C(2, 5), C(3, 4), C(1, 2, 4)],
}
CHI = {c: chi(c, p) for c in range(p)}
PAIRS = list(itertools.combinations(range(1, 7), 2))
def name_pair(pr): return '[%d%d]' % pr
def sg(v): return '+' if v == 1 else '-'
def sgs(al): return ''.join(sg(v) for v in al)
ok_all = True

# 0. the lists are the classes
for c in range(7):
    want = sorted(sorted(S) for S in (frozenset(sv) for r in range(7) for sv in itertools.combinations(range(1, 7), r))
                  if (8 - 2 * sum(S)) % p == c)
    have = sorted(sorted(S) for S in LIST[c])
    ok_all &= (want == have)
print('0. the class lists of Theorem N.10 are the classes 0..6 by values:', ok_all)

# 1. n_c and the pair parities
NV = {c: [sum(1 for S in SMALL[c] if v in S) % 2 for v in range(1, 7)] for c in range(7)}
EP = {c: [pr for pr in PAIRS if sum(1 for S in SMALL[c] if set(pr) <= S) % 2] for c in range(7)}
print('1. n_c (coefficients of b1..b6) and the pairs whose adjacency enters e_c:')
for c in range(7):
    print('   c = %d: n_c = %s  (%s);  e_c = %s' % (c, NV[c], ' + '.join('b%d' % v for v in range(1, 7) if NV[c][v - 1]) or '0',
                                                  ' + '.join(name_pair(pr) for pr in EP[c]) or '0'))

def adjvals(t):
    return {frozenset((t[k], t[(k + 1) % 6])) for k in range(6)}
def evec(t):
    A = adjvals(t)
    return {c: sum(1 for pr in EP[c] if frozenset(pr) in A) % 2 for c in range(7)}

# 2. the parities through small sets equal the direct parities (all placements, all alpha with product +1)
ok = True
for t in itertools.permutations(range(1, 7)):
    pos = {t[k]: k for k in range(6)}
    ev = evec(t)
    for al in SIG:
        if al[0] * al[1] * al[2] * al[3] * al[4] * al[5] != 1:
            continue
        b = {v: (0 if al[pos[v]] == 1 else 1) for v in range(1, 7)}
        for c in range(7):
            direct = 0
            for S in LIST[c]:
                x = [0] * 6
                for v in S: x[pos[v]] = 1
                direct += (sum(b[v] for v in S) + E(x)) % 2
            formula = (sum(NV[c][v - 1] * b[v] for v in range(1, 7)) + ev[c]) % 2
            ok &= (direct % 2 == formula)
print('2. L_c = n_c(b) + e_c on all 720 placements x 32 sign data of product +1:', ok)
ok_all &= ok

# 3. linear algebra over F2
rows = [NV[c] for c in range(1, 7)]
def mul(rows, b): return tuple(sum(r[i] * b[i] for i in range(6)) % 2 for r in rows)
allb = list(itertools.product([0, 1], repeat=6))
ker = [b for b in allb if mul(rows, b) == (0,) * 6]
image = set(mul(rows, b) for b in allb)
print('3. rank = %d, kernel = %s' % (6 - {1: 0, 2: 1, 4: 2, 8: 3}[len(ker)], ker))
leftker = [y for y in allb if all(sum(y[i] * rows[i][j] for i in range(6)) % 2 == 0 for j in range(6))]
print('   row relations (left kernel) = %s' % leftker)
ok = True
for r in allb:
    sols = [b for b in allb if mul(rows, b) == r]
    r1, r2, r3, r4, r5, r6 = r
    if (r2 + r3 + r4 + r5 + r6) % 2:
        ok &= (sols == [])
    else:
        pred = []
        for b3 in (0, 1):
            b4 = (r1 + r2 + r5 + r6) % 2; b5 = (r1 + r5 + r6) % 2; b6 = (r1 + r2 + r6) % 2
            b1 = (r2 + r5 + r6 + b3) % 2; b2 = (r1 + r2 + r3 + r5 + b3) % 2
            pred.append((b1, b2, b3, b4, b5, b6))
        ok &= (sorted(sols) == sorted(pred))
print('   the closed-form solution holds for all 64 right-hand sides:', ok)
ok_all &= ok

# 4. the identity sum e_c = [13]
tot = [pr for pr in PAIRS if sum(1 for c in range(1, 7) for S in SMALL[c] if set(pr) <= S) % 2]
ok = all(sum(evec(t)[c] for c in range(1, 7)) % 2 == (1 if frozenset((1, 3)) in adjvals(t) else 0)
         for t in itertools.permutations(range(1, 7)))
print('4. pairs in an odd number of the thirty small sets of classes 1..6:', [name_pair(pr) for pr in tot],
      '; sum_c e_c = [13] on all 720 placements:', ok)
ok_all &= ok

# 5. the candidates
TAU_I = lambda lam: {c: lam for c in range(1, 7)}
TAU_GC = lambda lam: {c: (lam + (1 if CHI[c] == -1 else 0)) % 2 for c in range(1, 7)}
def candidates(t, tail):
    """the sign data (as tuples by place) allowed by the six class conditions modulo 4, the total parity and the
    odd-place parity; returns (lam, list of (b by value, alpha by place)), with lam forced by the row relation."""
    ev = evec(t)
    eps = (ev[2] + ev[3] + ev[4] + ev[5] + ev[6]) % 2
    lam = eps if tail == 'I' else (1 + eps) % 2
    tau = TAU_I(lam) if tail == 'I' else TAU_GC(lam)
    r = [(tau[c] + ev[c]) % 2 for c in range(1, 7)]
    assert (r[1] + r[2] + r[3] + r[4] + r[5]) % 2 == 0
    out = []
    for b3 in (0, 1):
        b = {3: b3, 4: (r[0] + r[1] + r[4] + r[5]) % 2, 5: (r[0] + r[4] + r[5]) % 2, 6: (r[0] + r[1] + r[5]) % 2}
        b[1] = (r[1] + r[4] + r[5] + b3) % 2; b[2] = (r[0] + r[1] + r[2] + r[4] + b3) % 2
        if sum(b.values()) % 2:
            continue
        odd = sum(b[t[k]] for k in (0, 2, 4)) % 2
        if odd != (0 if tail == 'I' else 1):
            continue
        out.append((b, tuple((-1) ** b[t[k]] for k in range(6))))
    return lam, out, ev, eps

ok_img = (tuple(sum(NV[c]) % 2 for c in range(1, 7)) == tuple(1 if CHI[c] == 1 else 0 for c in range(1, 7)))
ok_neg = True; ok_c0I = True; ok_c0G = True; ok_as = True
for t in itertools.permutations(range(1, 7)):
    lamI, cI, ev, eps = candidates(t, 'I')
    lamG, cG, _, _ = candidates(t, 'Gc')
    ok_neg &= (sorted(tuple(-v for v in al) for _, al in cI) == sorted(al for _, al in cG))
    A = adjvals(t)
    e13 = -1 if frozenset((1, 3)) in A else 1
    # class 0 does not depend on b3: test it on both solutions of the linear system, before the parity checks
    for tail, lam in (('I', lamI), ('Gc', lamG)):
        tau = TAU_I(lam) if tail == 'I' else TAU_GC(lam)
        r = [(tau[c] + ev[c]) % 2 for c in range(1, 7)]
        for b3 in (0, 1):
            b4 = (r[0] + r[1] + r[4] + r[5]) % 2; b1 = (r[1] + r[4] + r[5] + b3) % 2
            a4 = (-1) ** b4; s13 = (-1) ** (b1 + b3) * e13
            ok_as &= (a4 * s13 == (1 if tail == 'I' else -1))
            if tail == 'I':
                nu = (-1) ** lam
                ok_c0I &= ((a4 == nu and s13 == nu) == ((ev[1] + ev[3] + ev[4]) % 2 == 0))
            else:
                ok_c0G &= (a4 * s13 == -1)
print('5. the n_c send (1,...,1) to [chi(c) = 1] = (1,0,1,1,0,0):', ok_img)
print('   on all 720 placements: Gc candidates = I candidates with every sign reversed:', ok_neg,
      '; a_4 s_13 = +1 for I and -1 for Gc (both kernel solutions):', ok_as,
      '; class 0 for I iff e1+e3+e4 = 0:', ok_c0I, '; class 0 automatic for Gc:', ok_c0G)
ok_all &= ok_img and ok_neg and ok_as and ok_c0I and ok_c0G

# 6. the fourteen orbit representatives
print('6. the fourteen orbit representatives (values at places 1..6):')
closing = []
tally = collections.Counter()
for t, size in placement_orbits((1, 2, 3, 4, 5, 6), p):
    A = adjvals(t)
    lamI, cI, ev, eps = candidates(t, 'I')
    e13 = 1 if frozenset((1, 3)) in A else 0
    print('   %s (orbit %2d): e1..e6 = %s, eps = %d, [13] = %d, e1+e3+e4 = %d, odd-place values %s' % (
        t, size, ''.join(str(ev[c]) for c in range(1, 7)), eps, e13, (ev[1] + ev[3] + ev[4]) % 2,
        sorted(t[k] for k in (0, 2, 4))))
    for tail in ('I', 'Gc'):
        lam, cands, _, _ = candidates(t, tail)
        if not cands:
            print('       %-2s: no candidate (the odd-place parity fails)' % tail); tally[(tail, 'none')] += 1
            continue
        assert len(cands) == 1
        b, al = cands[0]
        M = classsums(t, al, p)
        Ms = [M[c] for c in range(7)]
        if tail == 'I':
            nu = (-1) ** lam
            if M[0] != 4 * nu:
                verdict = 'fails at class 0 (M(0) = %d, needs %d)' % (M[0], 4 * nu); tally[(tail, 'class 0')] += 1
            else:
                bad = [c for c in range(1, 7) if M[c] != nu]
                if bad:
                    verdict = 'fails at class %d (M = %d, needs nu = %d)' % (bad[0], M[bad[0]], nu); tally[(tail, 'nonzero')] += 1
                else:
                    verdict = 'CLOSES, M = nu(4;1), nu = %d, kappa 9' % nu; tally[(tail, 'closes')] += 1
                    closing.append((t, size, tail, al))
        else:
            y = M[1]
            assert M[0] == 0
            bad = [c for c in range(2, 7) if M[c] != y * CHI[c]]
            if y not in (1, -1, 3, -3):
                verdict = 'fails at class 1 (y = %d)' % y; tally[(tail, 'nonzero')] += 1
            elif bad:
                verdict = 'y = M(1) = %d; fails at class %d (M = %d, needs %d)' % (y, bad[0], M[bad[0]], y * CHI[bad[0]])
                tally[(tail, 'nonzero')] += 1
            else:
                verdict = 'CLOSES, M = y chi, y = %d, kappa %d' % (y, 13 * y * y); tally[(tail, 'closes')] += 1
                closing.append((t, size, tail, al))
        bstr = ''.join(str(b[v]) for v in range(1, 7))
        print('       %-2s: lambda = %d, bits b1..b6 = %s, alpha = %s, M(0..6) = %s: %s' % (tail, lam, bstr, sgs(al), Ms, verdict))
print('   tally:', dict(sorted(tally.items())))

# 7. consistency checks (not part of the proof)
ok = True
for t, size in placement_orbits((1, 2, 3, 4, 5, 6), p):
    for tail in ('I', 'Gc'):
        pats = ([{c: (4 * nu if c == 0 else nu) for c in range(p)} for nu in (1, -1)] if tail == 'I'
                else [{c: y * CHI[c] for c in range(p)} for y in (1, -1, 3, -3)])
        brute4 = sorted(al for al in ALPHAS[tail] if any(all((classsums(t, al, p)[c] - tg[c]) % 4 == 0 for c in range(p)) for tg in pats))
        ok &= (brute4 == sorted(al for _, al in candidates(t, tail)[1]))
        brute = sorted(al for al in ALPHAS[tail] if pattern(classsums(t, al, p), p, tail))
        ok &= (brute == sorted(al for (tt, _, tl, al) in closing if tt == t and tl == tail))
print('7. consistency: candidates = modulo-4 survivors, closing data = full class-sum search, at every representative:', ok)
ok_all &= ok
for tail in ('I', 'Gc'):
    pairs = sum(size for (t, size, tl, al) in closing if tl == tail)
    print('   %-2s: closing (placement, sign datum) pairs %d, words %d' % (tail, pairs, 4 * pairs))
for t, size, tail, al in closing:
    print('   closes: %s (orbit %d) %s %s' % (t, size, tail, sgs(al)))
print('ALL HOLD:', ok_all)
