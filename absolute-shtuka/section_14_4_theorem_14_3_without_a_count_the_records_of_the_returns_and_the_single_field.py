#!/usr/bin/env python3
"""The rest of Theorem 1 without the count, the records of the returns, the fewest crossings inside one drawing, and
the single field (foundations, phase 10, 24 December 2026).

P3 is dropped, and a single field is meant as the unique form with one internal unit on
the hexad with no crossing. The task of phase 10: prove that the step is one-to-one and that the closure is
finite from Dedekind's chains alone; derive the record that tells the second return from the first, or show that it
amounts to a covering; say whether the fewest crossings can be decided inside one drawing on every circle; place
the independent note on the single field in the ledger; mark P3 as dropped (fork 13).

Builds on: THE-REST-OF-THEOREM-1-THE-RECORD-THE-FEWEST-CROSSINGS-AND-THE-SINGLE-FIELD-2026-12-24.md (Results 47 to 60,
whose computational statements this program pins); the_crossings_stated_as_our_description_check.py (imported by path
after its sha256 is checked against SHA256.txt, for a second curve count and the six lines on nine marks);
PREMISE-LEDGER-FROM-THE-CLOSURE-TO-THE-LINE.md (the phase-5 rows L23 and L24 and the phase-10 addendum, read);
THE-CHAIN-FROM-THE-CLOSURE-TO-THE-LINE-SUMMIT-TEXT-2026-12-24.md and
THE-COUNTS-AS-RETURNS-AND-THE-LOOPS-FROM-THE-CLOSURE-2026-12-24.md (read); at phase 10b, the ledger's phase-10b
addendum, theorem-u's THEOREM-U-UNDER-U-PRIME-2026-12-24.md (Results 1, 2, 7 and 8) and the draft of Section 14.4
(read). Theorem-u's exchange note and the independent note on the single field were read at source; their numbers on nine and twelve marks are recomputed here by code
written afresh (curve counter, crossing test, exchange distances, cyclotomic arithmetic, field axioms).

Pinned, all exact:
- On every map of one to five places with every base place, and of six places with base 0, that satisfies Dedekind's
  beta (1,439 maps, 273 of them closures): every place x lies in A(x), the chain of the base under the map redirected
  at x to the base; A(base) is the base alone; A(x) is the base with the images of its other places; the step is
  one-to-one on A(x) without x and carries none of those places to the base; A(phi(x)) is A(x) with phi(x) added at
  every place but one, where A(x) is everything; with gamma negated that place is the preimage of the base and the
  step is a single cycle. Up to four places the chains are also computed as Dedekind's common parts of all closed
  parts (section 44), with equal results.
- Along every closure of up to six places the stopped chains grow by one place at a time from the base; every
  one-to-one self-map of a set of up to six elements with z added moved off z gives, by the pigeonhole exchange, a
  one-to-one self-map of the smaller set (719 cases).
- Records over the closures of one to four places, on every map of one to six states with base 0: pi exists exactly
  when N divides the cycle length, it is onto, and the record tells the second return from the first exactly as
  Result 50 states. 1,718 records; 409 return (399 tell, 10 do not); 1,309 do not (710 tell by a covering of degree at
  least two, 296 by a segment longer than one return, 303 do not tell). The saturating counter is of the last kind.
- The odometer on k-tuples of places (N = 1 to 5, k = 1 to 3) is one cycle of N^k states covering the closure with
  N^(k-1) states over each place, and its states over the start at the first N^(k-1) returns are distinct.
- Nine marks: six lines in one stroke with every switch open (the same six as the imported module), 15 crossings on
  class A and 19 on class B; no two share four chords; each line of B shares three chords with exactly two lines of
  A; E_2 holds on all six and E_3 on class A.
- Twelve marks, triangle 0-4-8: 2,083 of the 20,160 closed lines through the other nine marks are one stroke with
  every switch open; the fewest is 19, on three lines; the least lowering exchange takes 2 chords on 2,025 lines, 3 on
  51 and 4 on 4; E_2 holds on 58 lines, E_3 on 7 (three at 19, three at 20, one at 21), E_4 on the three at 19; the
  line 1-3-6-9-11-2-5-7-10 is one stroke with every switch open and has 21 crossings.
- The 126 crossing points of the chords of the regular nine-gon are distinct in the ninth cyclotomic field, and each
  lies on both of its chords; the regular hexagon's 15 give 13 distinct points.
- The 60 closed lines through the six marks have 0 crossings on 1, 1 on 9, 2 on 21, 3 on 14, 5 on 6, 6 on 6 and 7 on 3;
  only 1-2-4-5-7-8 has none, and the reptend line has 3; of the 360 through the seven marks only 9-1-2-4-5-7-8 has
  none, and it is the passage's first-return order on them; the leading digits of r/7 are 1, 2, 4, 5, 7, 8.
- With the line as multiplication, exactly two of the 5,040 maps x -> x + 1 give a field, with cycles 9-1-2-4-5-7-8
  and 9-1-5-7-2-4-8; the two addition tables are the same for each of the six choices of the identity; inversion
  exchanges them and the mirror keeps each; their cycles x -> x + a have 0, 7, 14 and 3, 2, 10 crossings; in the
  labels r the harmonic addition is r -> r + 1 and the line is r -> 3r modulo 7.
- Without P3: of the 208 drawings of the triangle with chords giving each mark off it no chord end or two, 48 are one
  stroke with every switch open, 113 with every switch crossed and none with every switch closed, by this program's
  counter and by the imported one; the fewest over the 161, a crossed switch counting one crossing, is 3, the
  triangle alone with every switch crossed; with the scalar through all six marks as one closed line that is not
  their polygon, the fewest is 15 open (class A) and 18 crossed (1-2-4-8-7-5, 1-2-7-5-4-8, 1-5-4-2-7-8).
- Under U′ (phase 10b, fork 14), the switch of the vector's marks and the switch of the scalar's marks set
  independently on the 60 closed lines through the six marks: 42 of the 540 drawings are one stroke (open and open
  6, open and crossed 6, crossed and open 3, crossed and crossed 27), none with a closed switch; the fewest, 15, on
  the three lines of class A with every switch open, at least 18 with a crossed switch, the counts present 15, 18,
  19, 20, 21, 22, 25 and 28; the convex hexagon one stroke under none of the nine settings (2, 2, 3, 3, 4, 4, 4, 4
  and 7 closed curves); the triangle alone one stroke only with its switch crossed, with 3 crossings. Read with the
  maps that also fix the start, over the scalars through four or six marks that the mirror keeps: the class form's
  fewest is 9, on 1-4-8-5 and 2-4-7-5 with every switch open; the five orbits' fewest is 5, on 1-2-8-7 closed at
  1, 3, 6 and 8 or at 2, 3, 6 and 7; on six marks 9 (1-2-4-8-7-5, five settings, each with closed switches); with no
  closed switch 9; on six marks without the mirror 7.
- The texts: the note's Results 47 to 60 and its W table, equal to the ledger's phase-10 rows, with their count; the
  ledger's two restated rows and its count with fork 13 taken, 1, 15, 13, 1 and 1; the rows L23 and L24 kept and marked
  in place; the draft text's paragraph on the proof without the count, its restated count, table and open questions.
  At phase 10b: the ledger's row L20 restated as U′, one switch for each orbit of the maps of the circle that keep
  the vector, applying no choice, with the count unchanged, the old wording kept as withdrawn in the phase-4 and
  phase-5 rows, and fork 15; the draft text's rows L19, L20 and L21, the first listing kept in a dated note, the
  withdrawn sentence kept in Section 4, six alternatives and the paragraph on fork 15 after them.

Restated at phase 10b, 24 December 2026, with fork 14 decided for the weaker premise:
the curve counter takes one type for every mark or a type for each mark; the twelfth test pins the rows
that rest on L20 under U′; the statement test checks the restated row. The phase-10 run, 11 of 11 under the hash
781bbf78, is kept beside this program as its .phase-10.out.txt.

READING, open (may or may not be physics in terms of our current understanding): the author's single field, the one line
without crossing through the hexad read as the one internal unit and as the field's addition, stays the author's.
"""
import hashlib
import importlib.util
import itertools
import os
import re
import sys
import time
import traceback
from collections import Counter
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
SHAS = os.path.join(HERE, 'data', 'section_14_4_the_recorded_hashes_of_the_modules_imported_by_path.txt')
DEP = 'section_14_4_library_the_crossings_of_the_line_stated_as_a_description.py'
NOTE = os.path.join(HERE, 'data', 'section_14_4_the_notes_that_the_twelfth_test_reads', 'THE-REST-OF-THEOREM-1-THE-RECORD-THE-FEWEST-CROSSINGS-AND-THE-SINGLE-FIELD-2026-12-24.md')
LEDGER = os.path.join(HERE, 'data', 'section_14_4_the_notes_that_the_twelfth_test_reads', 'PREMISE-LEDGER-FROM-THE-CLOSURE-TO-THE-LINE.md')
SUMMIT = os.path.join(HERE, 'data', 'section_14_4_the_notes_that_the_twelfth_test_reads', 'THE-CHAIN-FROM-THE-CLOSURE-TO-THE-LINE-SUMMIT-TEXT-2026-12-24.md')
PHASE9 = os.path.join(HERE, 'data', 'section_14_4_the_notes_that_the_twelfth_test_reads', 'THE-COUNTS-AS-RETURNS-AND-THE-LOOPS-FROM-THE-CLOSURE-2026-12-24.md')
P5_HEAD = '## Addendum: the two clauses of requirement (3)'
LATER_HEADS = ('## Addendum: S read in places', '## Addendum: the three forks taken',
               '## Addendum: the vector and its one placement derived from what the object is for',
               '## Addendum: the fewest crossings taken for L28, and the counts and the loops placed')
P10_HEAD = '## Addendum: the rest of Theorem 1, the records, the fewest crossings inside one drawing, the single field'
P10B_HEAD = '## Addendum: L20 restated as U′, the weaker premise, and fork 15'


def _load_dependency():
    path = os.path.join(HERE, DEP)
    digest = hashlib.sha256(open(path, 'rb').read()).hexdigest()
    recorded = []
    for ln in open(SHAS, encoding='utf-8'):
        fields = ln.split()
        if len(fields) >= 2 and fields[1] == DEP:
            recorded.append(fields[0])
    assert recorded and recorded[-1] == digest, (DEP + ' differs from its recorded hash', digest)
    spec = importlib.util.spec_from_file_location('crossings', path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod, digest


CR, CR_DIGEST = _load_dependency()


# ------------------------------------------------------------------- Theorem 1 by the stopped chains (Results 47, 48)

def chain_lfp(phi, part):
    """The chain of a part under phi, as the least part containing it that phi carries into itself."""
    seen, stack = set(part), list(part)
    while stack:
        y = phi[stack.pop()]
        if y not in seen:
            seen.add(y)
            stack.append(y)
    return frozenset(seen)


def chain_meet(phi, part, n):
    """Dedekind's section 44: the common part of all parts that contain the part and are carried into themselves."""
    out = frozenset(range(n))
    for mask in range(1 << n):
        K = frozenset(i for i in range(n) if mask >> i & 1)
        if part <= K and all(phi[k] in K for k in K):
            out &= K
    return out


def stopped(phi, x, base, n):
    """A(x): the chain of the base under phi redirected at x to the base."""
    phix = list(phi)
    phix[x] = base
    return chain_lfp(phix, frozenset([base])), (chain_meet(phix, frozenset([base]), n) if n <= 4 else None)


def regular(phi, x, base, A):
    images = [phi[y] for y in A - {x}]
    return len(set(images)) == len(images) and base not in images


def test_the_stopped_chains_prove_the_step_one_to_one_on_every_small_map():
    stats = Counter()
    for n in range(1, 7):
        bases = range(n) if n <= 5 else [0]
        S = frozenset(range(n))
        for phi in itertools.product(range(n), repeat=n):
            for base in bases:
                if chain_lfp(phi, [base]) != S:
                    continue
                stats['beta'] += 1
                if n <= 4:
                    assert chain_meet(phi, frozenset([base]), n) == S
                A = {}
                for x in range(n):
                    A[x], meet = stopped(phi, x, base, n)
                    assert meet is None or meet == A[x]
                assert A[base] == frozenset([base])
                second = []
                for x in range(n):
                    assert x in A[x]
                    assert A[x] == frozenset([base]) | frozenset(phi[y] for y in A[x] - {x})
                    assert regular(phi, x, base, A[x])
                    if phi[x] in A[x]:
                        second.append(x)
                        assert A[x] == S
                    else:
                        assert A[phi[x]] == A[x] | {phi[x]}
                assert len(second) == 1
                if base in phi:
                    stats['closure'] += 1
                    assert phi[second[0]] == base and len(set(phi)) == n
                    assert all(chain_lfp(phi, [x]) == S for x in range(n))
                else:
                    assert len(set(phi)) < n
    assert dict(stats) == {'beta': 1439, 'closure': 273}
    return dict(stats)


def test_the_stopped_chains_grow_by_one_place_and_the_pigeonhole_step_keeps_finiteness():
    grown = 0
    for n in range(1, 7):
        for perm in itertools.permutations(range(1, n)):
            order = (0,) + perm
            phi = [None] * n
            for i in range(n):
                phi[order[i]] = order[(i + 1) % n]
            x, A = 0, frozenset([0])
            while phi[x] != 0:
                Ax, _ = stopped(phi, x, 0, n)
                assert Ax == A
                x, A = phi[x], A | {phi[x]}
                grown += 1
            assert stopped(phi, x, 0, n)[0] == frozenset(range(n))
    cases = 0
    for k in range(0, 6):
        A, z = frozenset(range(k)), k
        B = sorted(A | {z})
        for img in itertools.permutations(B):
            f = dict(zip(B, img))
            if f[z] == z:
                assert {f[y] for y in A} == A
                continue
            w = f[z]
            (u,) = [y for y in A if f[y] == z]
            g = {y: (w if y == u else f[y]) for y in A}
            assert set(g.values()) == A
            cases += 1
    assert cases == 719
    return 'stopped chains grown one place at a time %d times; %d pigeonhole exchanges' % (grown, cases)


# ------------------------------------------------------------------------------------- the records (Results 50, 51)

def orbit(rho, r0, steps):
    out = [r0]
    for _ in range(steps):
        out.append(rho[out[-1]])
    return out


def test_every_record_that_tells_the_second_return_from_the_first_is_a_covering_or_has_a_segment_that_does_not_return():
    stats = Counter()
    for n in range(1, 7):
        for rho in itertools.product(range(n), repeat=n):
            if chain_lfp(rho, [0]) != frozenset(range(n)):
                continue
            first = {}
            for i, r in enumerate(orbit(rho, 0, n)):
                if r in first:
                    t, L = first[r], i - first[r]
                    break
                first[r] = i
            returns = 0 in rho
            assert returns == (t == 0)
            for N in range(1, 5):
                pi, ok = {}, True
                for k, r in enumerate(orbit(rho, 0, 3 * n * N)):
                    if r in pi and pi[r] != k % N:
                        ok = False
                        break
                    pi[r] = k % N
                assert ok == (L % N == 0)
                if not ok:
                    continue
                assert set(pi.values()) == set(range(N))
                seq = orbit(rho, 0, 2 * N)
                tells = seq[N] != seq[2 * N]
                if tells:
                    assert pi[seq[N]] == pi[seq[2 * N]] == 0 and len(set(pi.values())) < n
                if returns:
                    assert n % N == 0 and set(Counter(pi.values()).values()) == {n // N}
                    assert tells == (n // N >= 2)
                    stats['returns, tells' if tells else 'returns, does not tell'] += 1
                else:
                    assert set(Counter(pi[r] for r in orbit(rho, 0, n)[t:t + L]).values()) == {L // N}
                    assert tells == (L // N >= 2 or t > N)
                    kind = 'covering' if L // N >= 2 else ('segment' if t > N else 'none')
                    stats['does not return, ' + (('tells by ' + kind) if tells else 'does not tell')] += 1
    assert dict(stats) == {'returns, tells': 399, 'returns, does not tell': 10,
                           'does not return, tells by covering': 710, 'does not return, tells by segment': 296,
                           'does not return, does not tell': 303}
    assert orbit([1, 2, 2], 0, 4) == [0, 1, 2, 2, 2]
    return dict(stats)


def test_the_odometer_on_tuples_of_places_is_a_closure_covering_the_closure():
    for N in range(1, 6):
        for k in range(1, 4):
            def step(x):
                x = list(x)
                for i in range(k):
                    x[i] = (x[i] + 1) % N
                    if x[i] != 0:
                        break
                return tuple(x)
            start = tuple([0] * k)
            seen, x = [start], start
            for _ in range(N ** k - 1):
                x = step(x)
                seen.append(x)
            assert step(x) == start and len(set(seen)) == N ** k
            assert set(Counter(s[0] for s in seen).values()) == {N ** (k - 1)}
            assert all(seen[j][0] == j % N for j in range(N ** k))
            over = [seen[j * N] for j in range(N ** (k - 1))]
            assert len(set(over)) == N ** (k - 1)
    return 'N = 1 to 5, k = 1 to 3'


# ------------------------------------------------------------------- drawings, a curve counter written afresh

def curves(n, chords, switch):
    """Closed curves of the circle's n arcs and the chords, with one switch type at every mark that carries chord
    ends, or, when switch is a dict (phase 10b, for U′), the type it gives each such mark: at such a mark the order is
    forward arc, nearer chord, farther chord, backward arc (Definition 2.2)."""
    ends = {x: [] for x in range(n)}
    for j, (a, b) in enumerate(chords):
        ends[a].append((('c', j, 0), b))
        ends[b].append((('c', j, 1), a))
    mate = {}
    for x in range(n):
        fwd, bwd = ('a', x, 0), ('a', (x - 1) % n, 1)
        if not ends[x]:
            pairs = [(fwd, bwd)]
        else:
            assert len(ends[x]) == 2
            (h1, _), (h2, _) = sorted(ends[x], key=lambda e: (e[1] - x) % n)
            kind = switch if isinstance(switch, str) else switch[x]
            pairs = {'open': [(fwd, h1), (h2, bwd)], 'closed': [(fwd, bwd), (h1, h2)],
                     'crossed': [(fwd, h2), (h1, bwd)]}[kind]
        for p, q in pairs:
            mate[p], mate[q] = q, p
    seen, count = set(), 0
    for h in mate:
        if h in seen:
            continue
        count += 1
        cur = h
        while cur not in seen:
            seen.add(cur)
            other = (cur[0], cur[1], 1 - cur[2])
            seen.add(other)
            cur = mate[other]
    return count


def crosses(n, c, d):
    a, b = c
    p, q = d
    if len({a, b, p, q}) < 4:
        return False

    def inside(x):
        return 0 < (x - a) % n < (b - a) % n
    return inside(p) != inside(q)


def crossing_number(n, chords):
    return sum(crosses(n, chords[i], chords[j]) for i in range(len(chords)) for j in range(i + 1, len(chords)))


def closed_lines(marks):
    first, rest = marks[0], marks[1:]
    for perm in itertools.permutations(rest):
        if perm[0] < perm[-1]:
            yield (first,) + perm


def line_chords(line):
    return [(line[i], line[(i + 1) % len(line)]) for i in range(len(line))]


def admissible(n):
    k = n // 3
    tri = [(0, k), (k, 2 * k), (2 * k, 0)]
    off = tuple(x for x in range(n) if x % k)
    out, total = [], 0
    for line in closed_lines(off):
        total += 1
        ch = line_chords(line)
        if curves(n, tri + ch, 'open') == 1:
            out.append((crossing_number(n, tri + ch), line, frozenset(frozenset(c) for c in ch)))
    return sorted(out), total


def exchange_distances(lines):
    fewest = min(x for x, _, _ in lines)
    d = {}
    for x, line, s in lines:
        if x > fewest:
            d[line] = min(len(s - s2) for x2, _, s2 in lines if x2 < x)
    return fewest, d


def nm(line):
    return '-'.join(map(str, line))


def test_on_nine_marks_the_least_lowering_exchange_takes_three_chords_exactly_off_class_a():
    lines, total = admissible(9)
    assert total == 60 and len(lines) == 6
    assert sorted(nm(l) for _, l, _ in lines) == sorted(CR.name(CR.canonical(l)) for l in CR.admissible_lines())
    A = [nm(l) for x, l, _ in lines if x == 15]
    B = [nm(l) for x, l, _ in lines if x == 19]
    assert A == CR.CLASS_A and B == CR.CLASS_B
    sets = {nm(l): s for _, l, s in lines}
    assert all(len(sets[p] & sets[q]) < 4 for p, q in itertools.combinations(sets, 2))
    assert all(sum(len(sets[b] & sets[a]) == 3 for a in A) == 2 for b in B)
    fewest, d = exchange_distances(lines)
    E2 = [nm(l) for x, l, _ in lines if x == fewest or d[l] > 2]
    E3 = [nm(l) for x, l, _ in lines if x == fewest or d[l] > 3]
    assert fewest == 15 and set(d.values()) == {3} and len(E2) == 6 and E3 == A
    return {'A': A, 'B': B, 'E_2': len(E2), 'E_3': E3}


def test_on_twelve_marks_exchanges_of_four_chords_decide_the_fewest_crossings():
    lines, total = admissible(12)
    assert total == 20160 and len(lines) == 2083
    fewest, d = exchange_distances(lines)
    P5 = [nm(l) for x, l, _ in lines if x == fewest]
    assert fewest == 19 and P5 == ['1-3-5-7-9-11-2-6-10', '1-3-5-7-10-2-6-9-11', '1-3-6-10-2-5-7-9-11']
    assert sorted(Counter(d.values()).items()) == [(2, 2025), (3, 51), (4, 4)]
    E = {k: [(x, nm(l)) for x, l, _ in lines if x == fewest or d[l] > k] for k in (2, 3, 4)}
    assert len(E[2]) == 58 and [x for x, _ in E[3]] == [19, 19, 19, 20, 20, 20, 21]
    assert [name for _, name in E[4]] == P5
    witness = (1, 3, 6, 9, 11, 2, 5, 7, 10)
    tri = [(0, 4), (4, 8), (8, 0)]
    assert curves(12, tri + line_chords(witness), 'open') == 1
    assert crossing_number(12, tri + line_chords(witness)) == 21
    return {'admissible': len(lines), 'fewest': fewest, 'E_2': len(E[2]), 'E_3': len(E[3]), 'E_4': len(E[4])}


# ------------------------------------------------------------------------------ the crossing points, exactly (Result 55)

def cyclotomic(n):
    """Coefficients (constant first) of the n-th cyclotomic polynomial, by dividing x^n - 1 by the others."""
    def divide(num, den):
        num = list(num)
        q = [0] * (len(num) - len(den) + 1)
        for i in range(len(q) - 1, -1, -1):
            c = num[i + len(den) - 1] // den[-1]
            q[i] = c
            for j, dj in enumerate(den):
                num[i + j] -= c * dj
        assert all(v == 0 for v in num[:len(den) - 1])
        return q
    poly = [-1] + [0] * (n - 1) + [1]
    for d in range(1, n):
        if n % d == 0:
            poly = divide(poly, cyclotomic(d))
    return poly


class Field:
    """The field generated by a primitive n-th root of unity z, as vectors of rationals on 1, z, ..., z^(D-1)."""

    def __init__(self, n):
        self.n, self.phi = n, cyclotomic(n)
        self.D = len(self.phi) - 1

    def reduce(self, c):
        c = list(c)
        for k in range(len(c) - 1, self.D - 1, -1):
            v = c[k]
            if v:
                c[k] = 0
                for j in range(self.D):
                    c[k - self.D + j] -= v * self.phi[j]
        c = c[:self.D] + [Fraction(0)] * (self.D - len(c))
        return tuple(Fraction(x) for x in c)

    def mul(self, a, b):
        c = [Fraction(0)] * (2 * self.D)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        c[i + j] += x * y
        return self.reduce(c)

    def add(self, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple(x - y for x, y in zip(a, b))

    def power(self, k):
        c = [Fraction(0)] * (k % self.n + 1)
        c[k % self.n] = Fraction(1)
        return self.reduce(c)

    def conj(self, a):
        out = [Fraction(0)] * self.D
        for i, x in enumerate(a):
            if x:
                out = list(self.add(out, tuple(x * y for y in self.power(-i))))
        return tuple(out)

    def inv(self, a):
        D = self.D
        cols = [self.mul(a, tuple(Fraction(1) if i == j else Fraction(0) for i in range(D))) for j in range(D)]
        M = [[cols[j][i] for j in range(D)] + [Fraction(1) if i == 0 else Fraction(0)] for i in range(D)]
        for c in range(D):
            p = next(r for r in range(c, D) if M[r][c] != 0)
            M[c], M[p] = M[p], M[c]
            pv = M[c][c]
            M[c] = [x / pv for x in M[c]]
            for r in range(D):
                if r != c and M[r][c] != 0:
                    f = M[r][c]
                    M[r] = [x - f * y for x, y in zip(M[r], M[c])]
        return tuple(M[i][D] for i in range(D))


def crossing_points(n):
    K = Field(n)
    Z = [K.power(k) for k in range(n)]
    pts = []
    for a, b, c, d in itertools.combinations(range(n), 4):
        p, q, r, s = Z[a], Z[c], Z[b], Z[d]
        pq, rs = K.mul(p, q), K.mul(r, s)
        z = K.mul(K.sub(K.mul(pq, K.add(r, s)), K.mul(rs, K.add(p, q))), K.inv(K.sub(pq, rs)))
        for u, v in ((p, q), (r, s)):
            w = K.mul(K.sub(z, u), K.inv(K.sub(v, u)))
            assert K.conj(w) == w
        pts.append(z)
    return pts


def test_the_crossing_points_of_the_nine_gon_are_distinct_and_the_hexagon_control_is_not():
    nine, six = crossing_points(9), crossing_points(6)
    assert cyclotomic(9) == [1, 0, 0, 1, 0, 0, 1] and cyclotomic(6) == [1, -1, 1]
    assert (len(nine), len(set(nine))) == (126, 126)
    assert (len(six), len(set(six))) == (15, 13)
    return 'nine-gon 126 of 126 distinct; hexagon 13 of 15'


# ---------------------------------------------------------------------------------------- the single field (57 to 59)

HEX = (1, 2, 4, 5, 7, 8)
SEVEN = (0, 1, 2, 4, 5, 7, 8)          # the mark 9 is written 0
LINE = (1, 4, 2, 8, 5, 7)


def own_crossings(line):
    return crossing_number(9, line_chords(line))


def test_the_harmonic_order_is_the_one_uncrossed_line_and_the_passages_order_on_the_seven_marks():
    six = list(closed_lines(HEX))
    dist = Counter(own_crossings(l) for l in six)
    assert len(six) == 60 and sorted(dist.items()) == [(0, 1), (1, 9), (2, 21), (3, 14), (5, 6), (6, 6), (7, 3)]
    assert [l for l in six if own_crossings(l) == 0] == [(1, 2, 4, 5, 7, 8)] and own_crossings(LINE) == 3
    seven = list(closed_lines(SEVEN))
    assert len(seven) == 360 and [l for l in seven if own_crossings(l) == 0] == [(0, 1, 2, 4, 5, 7, 8)]
    def first_return(x):
        y = (x + 1) % 9
        while y not in SEVEN:
            y = (y + 1) % 9
        return y
    walk = [0]
    for _ in range(6):
        walk.append(first_return(walk[-1]))
    assert tuple(walk) == (0, 1, 2, 4, 5, 7, 8) and first_return(8) == 0
    assert [10 * r // 7 for r in range(1, 7)] == [1, 2, 4, 5, 7, 8]
    return dict(sorted(dist.items()))


def multiplication(identity):
    i0 = LINE.index(identity)
    pos = {LINE[(i0 + p) % 6]: p for p in range(6)}
    at = {p: m for m, p in pos.items()}

    def m(x, y):
        return 0 if x == 0 or y == 0 else at[(pos[x] + pos[y]) % 6]
    return m


def addition_from(succ, m):
    def div(x, y):
        return next(z for z in SEVEN if m(y, z) == x)
    tab = {}
    for x in SEVEN:
        for y in SEVEN:
            tab[x, y] = x if y == 0 else m(y, succ[div(x, y)])
    E = SEVEN
    ok = (all(tab[x, y] == tab[y, x] for x in E for y in E)
          and all(tab[x, 0] == x for x in E)
          and all(any(tab[x, y] == 0 for y in E) for x in E)
          and all(tab[tab[x, y], z] == tab[x, tab[y, z]] for x in E for y in E for z in E)
          and all(m(x, tab[y, z]) == tab[m(x, y), m(x, z)] for x in E for y in E for z in E))
    return ok, tab


def test_given_the_line_two_additions_make_a_field_and_the_fewest_crossings_selects_the_harmonic_one():
    tables = {}
    for e in HEX:
        m = multiplication(e)
        found = []
        for img in itertools.permutations(SEVEN):
            succ = dict(zip(SEVEN, img))
            ok, tab = addition_from(succ, m)
            if ok:
                found.append((succ, tab))
        assert len(found) == 2
        tables[e] = sorted(tuple(sorted(t.items())) for _, t in found)
        if e == 1:
            cycles = []
            for succ, tab in found:
                x, c = 0, [0]
                for _ in range(6):
                    x = succ[x]
                    c.append(x)
                cycles.append(tuple(c))
            assert sorted(cycles) == [(0, 1, 2, 4, 5, 7, 8), (0, 1, 5, 7, 2, 4, 8)]
            by_cycle = {c: t for c, (_, t) in zip(cycles, found)}
    assert len(set(tuple(v) for v in tables.values())) == 1
    tH, tO = by_cycle[(0, 1, 2, 4, 5, 7, 8)], by_cycle[(0, 1, 5, 7, 2, 4, 8)]
    m1 = multiplication(1)
    inverse = {0: 0}
    inverse.update({x: next(y for y in HEX if m1(x, y) == 1) for x in HEX})
    mirror = {x: (-x) % 9 for x in SEVEN}

    def transport(tab, f):
        back = {v: k for k, v in f.items()}
        return {(x, y): f[tab[back[x], back[y]]] for x in SEVEN for y in SEVEN}
    assert transport(tH, inverse) == tO and transport(tO, inverse) == tH
    assert transport(tH, mirror) == tH and transport(tO, mirror) == tO
    def cycle_crossings(tab):
        out = {}
        for a in HEX:
            x, c = 0, [0]
            for _ in range(6):
                x = tab[x, a]
                c.append(x)
            out[a] = own_crossings(tuple(c))
        return sorted(set((min(a, (-a) % 9), v) for a, v in out.items()))
    assert cycle_crossings(tH) == [(1, 0), (2, 7), (4, 14)]
    assert cycle_crossings(tO) == [(1, 3), (2, 2), (4, 10)]
    assert own_crossings((0, 1, 5, 7, 2, 4, 8)) == 3 and own_crossings((1, 5, 7, 2, 4, 8)) == 3
    label = {0: 0}
    label.update({10 * r // 7: r for r in range(1, 7)})
    assert all(label[tH[x, 1]] == (label[x] + 1) % 7 for x in SEVEN)
    assert all(label[LINE[(i + 1) % 6]] == 3 * label[LINE[i]] % 7 for i in range(6))
    return {'harmonic cycles': cycle_crossings(tH), 'other cycles': cycle_crossings(tO)}


# -------------------------------------------------------------------------------------------------- P3 (Result 60)

TRI9 = [(0, 3), (3, 6), (6, 0)]


def two_factors(marks):
    marks = tuple(sorted(marks))
    if not marks:
        yield []
        return
    first = marks[0]
    for k in range(2, len(marks)):
        for others in itertools.combinations(marks[1:], k):
            cyc_marks = (first,) + others
            rest = tuple(x for x in marks if x not in cyc_marks)
            if len(rest) in (1, 2):
                continue
            for cyc in closed_lines(cyc_marks):
                for more in two_factors(rest):
                    yield [cyc] + more


def test_without_p3_the_scalar_comes_from_the_definition_and_then_p5_excludes_the_crossed_switch():
    drawings = []
    for s in (0, 3, 4, 5, 6):
        for support in itertools.combinations(HEX, s):
            drawings.extend(two_factors(support))
    assert len(drawings) == 208
    rows = []
    for f in drawings:
        ch = TRI9 + [c for cyc in f for c in line_chords(cyc)]
        for sw in ('open', 'closed', 'crossed'):
            k = curves(9, ch, sw)
            assert k == CR.curves_union_find(9, ch, sw)
            if k == 1:
                marks = {m for c in ch for m in c}
                x = crossing_number(9, ch) + (len(marks) if sw == 'crossed' else 0)
                rows.append((x, sw, f))
    assert Counter(sw for _, sw, _ in rows) == Counter({'open': 48, 'crossed': 113})
    rows.sort(key=lambda r: (r[0], r[1], [nm(c) for c in r[2]]))
    assert rows[0][:2] == (3, 'crossed') and rows[0][2] == [] and rows[1][0] > 3
    polygon = (1, 2, 4, 5, 7, 8)
    scalar = [r for r in rows if len(r[2]) == 1 and len(r[2][0]) == 6 and r[2][0] != polygon]
    open_ = sorted((x, nm(f[0])) for x, sw, f in scalar if sw == 'open')
    crossed = sorted((x, nm(f[0])) for x, sw, f in scalar if sw == 'crossed')
    assert [x for x, _ in open_[:3]] == [15, 15, 15] and [n for _, n in open_[:3]] == CR.CLASS_A
    assert crossed[0][0] == 18 and [n for x, n in crossed if x == 18] == ['1-2-4-8-7-5', '1-2-7-5-4-8', '1-5-4-2-7-8']
    assert all(sw != 'closed' for _, sw, _ in rows)
    return {'fewest without the scalar': rows[0][:2], 'with the scalar, open': open_[0][0],
            'with the scalar, crossed': crossed[0][0]}


# ------------------------------------------------------------------ U′, the weaker premise (phase 10b, fork 14)

VECTOR9 = (0, 3, 6)
TYPES = ('open', 'closed', 'crossed')
FIVE = ((0,), (3, 6), (1, 8), (2, 7), (4, 5))          # the orbits of the identity and the mirror x -> -x


def by_classes(classes, types):
    """A switch type for each mark of each class: the marks of a class share its type."""
    sw = {}
    for cls, kind in zip(classes, types):
        for m in cls:
            sw[m] = kind
    return sw


def with_crossed(ch, sw):
    marks = {m for c in ch for m in c}
    return crossing_number(9, ch) + sum(1 for m in marks if sw[m] == 'crossed')


def kept_by_the_mirror(line):
    chords = {frozenset(c) for c in line_chords(line)}
    return chords == {frozenset(((-a) % 9, (-b) % 9)) for a, b in line_chords(line)}


def test_under_u_prime_the_rows_that_rest_on_l20_keep_their_standing_and_the_start_fixed_orbits_reach_five():
    polygon = (1, 2, 4, 5, 7, 8)
    lines = list(closed_lines(HEX))
    assert len(lines) == 60
    rows, poly = [], {}
    for line in lines:
        ch = TRI9 + line_chords(line)
        for tv in TYPES:
            for ts in TYPES:
                sw = by_classes((VECTOR9, HEX), (tv, ts))
                k = curves(9, ch, sw)
                if tv == ts:
                    assert k == curves(9, ch, tv) == CR.curves_union_find(9, ch, tv)
                if line == polygon:
                    poly[(tv, ts)] = k
                if k == 1:
                    rows.append((with_crossed(ch, sw), nm(line), tv, ts))
    assert sorted(poly.values()) == [2, 2, 3, 3, 4, 4, 4, 4, 7]                      # L27
    assert len(rows) == 42                                                           # theorem-u: 42 of 531
    assert Counter((tv, ts) for _, _, tv, ts in rows) == Counter(
        {('open', 'open'): 6, ('open', 'crossed'): 6, ('crossed', 'open'): 3, ('crossed', 'crossed'): 27})   # L22
    rows.sort()
    assert [r[0] for r in rows[:3]] == [15, 15, 15] and [r[1] for r in rows[:3]] == CR.CLASS_A
    assert all(r[2:] == ('open', 'open') for r in rows[:3])                         # L29
    assert min(x for x, _, tv, ts in rows if 'crossed' in (tv, ts)) == 18           # L23
    assert sorted({x for x, _, _, _ in rows}) == [15, 18, 19, 20, 21, 22, 25, 28]
    alone = {kind: curves(9, TRI9, by_classes((VECTOR9,), (kind,))) for kind in TYPES}
    assert alone == {'open': 3, 'closed': 2, 'crossed': 1}                           # L24
    assert with_crossed(TRI9, by_classes((VECTOR9,), ('crossed',))) == 3
    found = {'class form': set(), 'five orbits': set(), 'five orbits, without the mirror': set()}
    for k in (2, 3):
        for chosen in itertools.combinations(((1, 8), (2, 7), (4, 5)), k):
            marks = tuple(sorted(m for pair in chosen for m in pair))
            for line in closed_lines(marks):
                ch = TRI9 + line_chords(line)
                on = sorted({m for c in ch for m in c})
                kept = kept_by_the_mirror(line)
                for name, classes in (('class form', (VECTOR9, marks)), ('five orbits', FIVE)):
                    for types in itertools.product(TYPES, repeat=len(classes)):
                        sw = by_classes(classes, types)
                        if curves(9, ch, sw) == 1:
                            rec = (with_crossed(ch, sw), len(marks), nm(line), tuple((m, sw[m]) for m in on))
                            if name == 'five orbits':
                                found['five orbits, without the mirror'].add(rec)
                            if kept:
                                found[name].add(rec)
    cf = sorted(found['class form'])
    assert cf[0][0] == 9 and [(r[2], {s for _, s in r[3]}) for r in cf if r[0] == 9] == [
        ('1-4-8-5', {'open'}), ('2-4-7-5', {'open'})]
    fo = sorted(found['five orbits'])
    at5 = [r for r in fo if r[0] == 5]
    assert fo[0][0] == 5 and [r[2] for r in at5] == ['1-2-8-7', '1-2-8-7']
    assert sorted(tuple(m for m, s in r[3] if s == 'closed') for r in at5) == [(1, 3, 6, 8), (2, 3, 6, 7)]
    six = [r for r in fo if r[1] == 6]
    assert min(r[0] for r in six) == 9
    at9 = [r for r in six if r[0] == 9]
    assert len(at9) == 5 and {r[2] for r in at9} == {'1-2-4-8-7-5'}
    assert all(any(s == 'closed' for _, s in r[3]) for r in at9)
    unclosed = [r for r in fo if all(s != 'closed' for _, s in r[3])]
    assert min(r[0] for r in unclosed) == 9
    assert sorted(r[2] for r in unclosed if r[0] == 9) == ['1-2-8-7', '1-2-8-7', '1-4-8-5', '2-4-7-5']
    assert min(r[0] for r in found['five orbits, without the mirror'] if r[1] == 6) == 7
    return {'one stroke under U′': len(rows), 'fewest': rows[0][0], 'fewest with a crossed switch': 18,
            'start fixed, class form': cf[0][0], 'start fixed, five orbits': fo[0][0]}


# ------------------------------------------------------------------------------------------------------ the texts

def table_rows(section, prefix):
    rows = []
    for line in section.split('\n'):
        m = re.match(r'\| (%s\d+) \|' % prefix, line)
        if m:
            rows.append((m.group(1), [c.strip() for c in line.split('|')][5]))
    return rows


def test_the_note_the_ledger_and_the_summit_text_state_phase_ten_in_place():
    note = open(NOTE, encoding='utf-8').read()
    heads = re.findall(r'^\*\*Result (\d+), ([^:]+):', note, flags=re.M)
    assert [int(h) for h, _ in heads] == list(range(47, 61))
    assert note.startswith('# ') and '"Drop P3"' in note.split('\n')[0]
    assert '"I mean a single field since it is the unique form with one internal unit on the hexad with no crossing"' \
        in note.split('\n')[0]
    assert '## Reading, open (may or may not be physics in terms of our current understanding)' in note
    assert 'SANDBOX until boarded' in note
    note_w = [ln for ln in note.split('\n') if re.match(r'\| W\d+ \|', ln)]
    text = open(LEDGER, encoding='utf-8').read()

    def part(head):
        return text.split(head)[1].split('\n## Addendum')[0]
    assert text.count(P10_HEAD) == 1
    p10 = part(P10_HEAD)
    assert [ln for ln in p10.split('\n') if re.match(r'\| W\d+ \|', ln)] == note_w and len(note_w) == 10
    w = table_rows(p10, 'W')
    assert [s for _, s in w] == ['derived', 'derived', 'placed under R2', 'placed under R2', 'derived', 'derived',
                                 'derived', 'derived', 'decided by a principle', 'placed under R2']
    sentence = 'Rows W1 to W10: 6 derived, 1 decided by a principle, 3 placed under R2 and 0 open.'
    assert sentence in note and sentence in p10
    assert table_rows(p10, 'L') == [('L23', 'derived'), ('L24', 'definition of the object')]
    status = dict(table_rows(part(P5_HEAD), 'L'))
    assert len(status) == 31 and status['L23'] == 'decided by a principle' and status['L24'] == 'derived'
    p5_rows = {ln.split('|')[1].strip(): ln for ln in part(P5_HEAD).split('\n') if re.match(r'\| L\d+ \|', ln)}
    assert "dropped at CC's word, follows from U, P4 and P5 (fork 13)" in p5_rows['L23']
    assert '*(Marked 24 December, phase 10' in p5_rows['L24']
    assert text.count(P10B_HEAD) == 1 and text.index(P10B_HEAD) > text.index(P10_HEAD)
    p10b = part(P10B_HEAD)
    assert table_rows(p10b, 'L') == [('L20', 'decided by a principle')]
    l20 = [c.strip() for c in [ln for ln in p10b.split('\n') if ln.startswith('| L20 |')][0].split('|')]
    assert l20[2].startswith('one switch for each orbit of the maps of the circle that keep the vector (U′)')
    assert l20[4].startswith('no choice, applied')
    assert 'U: one switch type at every mark that carries a line.' in p5_rows['L20']
    assert '*(Wording withdrawn 24 December, phase 10b' in p5_rows['L20']
    p4_l20 = [ln for ln in text.split('\n## Addendum')[0].split('\n') if ln.startswith('| L20 |')]
    assert len(p4_l20) == 1 and 'U: one switch at every mark.' in p4_l20[0]
    assert '*(Restated 24 December, phase 10b' in p4_l20[0]
    assert '**Fork 15 is open for CC' in p10b
    for head in LATER_HEADS + (P10_HEAD, P10B_HEAD):
        status.update(dict(table_rows(part(head), 'L')))
    counts = Counter(status.values())
    assert counts == Counter({'primitive': 1, 'derived': 15, 'decided by a principle': 13, 'placed under R2': 1,
                              'definition of the object': 1})
    assert ('1 primitive, 15 derived, 13 decided by a principle, 1 placed under R2, 1 definition of the object and '
            '0 open') in p10
    assert ('1 primitive, 15 derived, 13 decided by a principle, 1 placed under R2, 1 definition of the object and '
            '0 open') in p10b
    summit = open(SUMMIT, encoding='utf-8').read()
    comment, body = summit.split('-->', 1)
    assert 'Phase 10, 24 December' in comment
    assert '**The proof can be written without the count.**' in body
    assert ('One is the primitive, fifteen are consequences, fourteen apply the five principles, and one is a '
            "description in the observer's language.") in body
    assert 'fifteen are consequences, thirteen apply the five principles' in body
    assert '| L24 | the scalar exists | the clause of the definition of the object that gives the scalar |' in body
    assert 'a proof of that kind remains open' not in body
    opened = body.split('**Four questions remain open.**')[1].split('\n\n**')[0]
    assert len([ln for ln in opened.split('\n') if ln.startswith('- ')]) == 4
    assert 'no exchange of at most three chords that keeps one stroke lowers the crossings' in body
    assert not any(mark in summit for mark in '◆◇○✗')
    assert 'Phase 10b, 24 December' in comment
    assert '| L19 | the form of a mark | nothing else, applied |' in body
    assert ('| L20 | one switch for each orbit of the maps of the circle that keep the vector (U′) | no choice, '
            'applied |') in body
    assert '| L21 | one stroke | one closure, applied |' in body
    assert '| L19 to L21 |' not in body and '"the form of a mark; one switch type; one stroke"' in body
    assert 'Nothing else, applied to the switch, asks that one switch type serve every mark that carries a line' in body
    assert "*(Restated 24 December, phase 10b, at CC's decision of fork 14" in body
    alternatives = body.split('**Six alternatives are stated, and each is consistent with what precedes it.**')[1]
    alternatives = alternatives.split('\n## ')[0]
    assert len([ln for ln in alternatives.split('\n') if ln.startswith('- ')]) == 6
    assert '**How U′ is stated is open, in the class form or in the orbit form.**' in alternatives
    phase9 = open(PHASE9, encoding='utf-8').read()
    assert '*(Answered 24 December, phase 10' in phase9
    return {'results': len(heads), 'W rows': len(w), 'L20 at phase 10b': l20[4][:18],
            'L count with forks 13 and 14 taken': dict(counts)}


TESTS = [
    test_the_stopped_chains_prove_the_step_one_to_one_on_every_small_map,
    test_the_stopped_chains_grow_by_one_place_and_the_pigeonhole_step_keeps_finiteness,
    test_every_record_that_tells_the_second_return_from_the_first_is_a_covering_or_has_a_segment_that_does_not_return,
    test_the_odometer_on_tuples_of_places_is_a_closure_covering_the_closure,
    test_on_nine_marks_the_least_lowering_exchange_takes_three_chords_exactly_off_class_a,
    test_on_twelve_marks_exchanges_of_four_chords_decide_the_fewest_crossings,
    test_the_crossing_points_of_the_nine_gon_are_distinct_and_the_hexagon_control_is_not,
    test_the_harmonic_order_is_the_one_uncrossed_line_and_the_passages_order_on_the_seven_marks,
    test_given_the_line_two_additions_make_a_field_and_the_fewest_crossings_selects_the_harmonic_one,
    test_without_p3_the_scalar_comes_from_the_definition_and_then_p5_excludes_the_crossed_switch,
    test_under_u_prime_the_rows_that_rest_on_l20_keep_their_standing_and_the_start_fixed_orbits_reach_five,
    test_the_note_the_ledger_and_the_summit_text_state_phase_ten_in_place,
]

if __name__ == '__main__':
    t0 = time.time()
    print('%s sha256 %s (equal to its recorded hash)' % (DEP, CR_DIGEST))
    failures = 0
    for test in TESTS:
        t1 = time.time()
        try:
            result = test()
            print('PASS %s (%.1f s): %s' % (test.__name__, time.time() - t1, result))
        except Exception:
            failures += 1
            print('FAIL %s' % test.__name__)
            traceback.print_exc(file=sys.stdout)
    print('%d of %d passed in %.1f s; FAILURES: %d' % (len(TESTS) - failures, len(TESTS), time.time() - t0, failures))
    sys.exit(1 if failures else 0)
