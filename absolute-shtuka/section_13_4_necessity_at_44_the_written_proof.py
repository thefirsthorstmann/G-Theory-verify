"""section_13_4_necessity_at_44_the_written_proof.py -- level 44 (p = 11), tails Ga and Gb: the written proof through Lemma N.12 (Proposition N.14).

Written 24 December 2026.  Run: python3 section_13_4_necessity_at_44_the_written_proof.py > outputs/section_13_4_necessity_at_44_the_written_proof.out.txt
Builds on section_13_4_library_the_hexagon_form_of_the_two_axis_class_sums.py (class sums M(c), called N(c) there) and on the class lists of Theorem N.8.
Type {1,1,1,3,4,5}: A = the three places of 1, P3, P4, P5 the places of 3, 4, 5.  Bits: b3, b4, b5 at P3, P4, P5,
sigma_A = the sum of the bits over A; E(A) = the number of hexagon edges inside A, d_j = the number of places of A
adjacent to P_j, [35] = 1 when P3 and P5 are adjacent (all modulo 2).  Tails Ga and Gb have product of alpha -1.

Pinned, all exact:
  - on all 120 placements and the 32 sign data of product -1, the class parities are
        L_2 = b3 + E(A),                     L_4 = b3 + b4 + sigma_A + d3,
        L_1 = b3 + b5 + sigma_A + [35] + d3 + d4,
        L_5 = b3 + b4 + b5 + sigma_A + E(A) + d4,   L_3 = b3 + b4 + b5 + d3 + d5;
  - with lambda = [y = 3 (mod 4)], the targets are L_1 = L_4 = lambda and L_2 = L_3 = L_5 = 1 + lambda; together with
    the total parity sigma_A + b3 + b4 + b5 = 1 they are solvable iff (*) [35] = E(A) + d3 + d4 + d5, and then
    exactly lambda = E(A) + d4, b3 = 1 + d4, b4 = 1 + E(A) + d3 + [35], b5 = 1 + E(A) + d3 + d4, sigma_A = [35]
    (checked on all 120 placements over all values of the unknowns);
  - (*) holds at 4 of the 10 orbit representatives: (1,1,1,3,4,5), (1,1,3,5,1,4), (1,1,4,1,3,5), (1,3,1,4,1,5);
  - at these four, with v1, v2 the signs at the first two places of A and the third equal to (-1)^[35] v1 v2, the
    class sums M(1), ..., M(5) are the polynomials printed below (checked at all four (v1, v2));
  - M(2) + M(4) = 0 is necessary (Legendre pattern, chi(2) = -1, chi(4) = 1); solving leaves exactly one closing datum:
    placement (1,1,3,5,1,4), v1 = v2 = 1, alpha = (+,+,-,-,-,+), tail Gb, y = -1, kappa 11;
  - consistency (not part of the proof): the closing set found from the full class sums at the 10 representatives is
    that one datum; with the five scaling images of the type, the free orbit of 12 placements and the four sign
    vectors per sign datum this gives 240 words, 120 for each of Ga and Gb, as in Table 7.1.
"""
import sys, os, itertools, collections
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from section_13_4_library_the_hexagon_form_of_the_two_axis_class_sums import ALPHAS, SIG, X6, E, val, classsums, placement_orbits, chi, pattern, profile

p = 11
TY = (1, 1, 1, 3, 4, 5)
CHI = {c: chi(c, p) for c in range(p)}
def adj(i, j): return (i - j) % 6 in (1, 5)
def sg(v): return '+' if v == 1 else '-'
def sgs(al): return ''.join(sg(v) for v in al)
ok_all = True

def invariants(t):
    A = [k for k in range(6) if t[k] == 1]
    P3, P4, P5 = t.index(3), t.index(4), t.index(5)
    EA = sum(1 for i, j in itertools.combinations(A, 2) if adj(i, j)) % 2
    d = {j: sum(1 for a in A if adj(a, P)) % 2 for j, P in ((3, P3), (4, P4), (5, P5))}
    e35 = 1 if adj(P3, P5) else 0
    return A, P3, P4, P5, EA, d, e35

def classes(t):
    C = collections.defaultdict(list)
    for x in X6:
        C[val(t, x, p)].append(x)
    return C

# 1. the class parities
ok = True
for t in sorted(set(itertools.permutations(TY))):
    A, P3, P4, P5, EA, d, e35 = invariants(t)
    C = classes(t)
    for al in SIG:
        if al[0] * al[1] * al[2] * al[3] * al[4] * al[5] != -1:
            continue
        b = [0 if v == 1 else 1 for v in al]
        b3, b4, b5 = b[P3], b[P4], b[P5]
        sA = sum(b[a] for a in A) % 2
        L = {c: sum((sum(b[k] for k in range(6) if x[k]) + E(x)) % 2 for x in C[c]) % 2 for c in (1, 2, 3, 4, 5)}
        F = {2: (b3 + EA) % 2, 4: (b3 + b4 + sA + d[3]) % 2, 1: (b3 + b5 + sA + e35 + d[3] + d[4]) % 2,
             5: (b3 + b4 + b5 + sA + EA + d[4]) % 2, 3: (b3 + b4 + b5 + d[3] + d[5]) % 2}
        ok &= (L == F)
print('1. the five class parities L_1..L_5 agree with the formulas on all 120 placements x 32 sign data:', ok)
ok_all &= ok

# 2. the solution of the system modulo 4
ok = True
for t in sorted(set(itertools.permutations(TY))):
    A, P3, P4, P5, EA, d, e35 = invariants(t)
    sols = []
    for b3, b4, b5, sA, lam in itertools.product([0, 1], repeat=5):
        if (sA + b3 + b4 + b5) % 2 != 1:
            continue
        eqs = [(b3 + EA) % 2 == (1 + lam) % 2, (b3 + b4 + sA + d[3]) % 2 == lam,
               (b3 + b5 + sA + e35 + d[3] + d[4]) % 2 == lam, (b3 + b4 + b5 + sA + EA + d[4]) % 2 == (1 + lam) % 2,
               (b3 + b4 + b5 + d[3] + d[5]) % 2 == (1 + lam) % 2]
        if all(eqs):
            sols.append((b3, b4, b5, sA, lam))
    star = (e35 + EA + d[3] + d[4] + d[5]) % 2 == 0
    pred = [((1 + d[4]) % 2, (1 + EA + d[3] + e35) % 2, (1 + EA + d[3] + d[4]) % 2, e35, (EA + d[4]) % 2)] if star else []
    ok &= (sols == pred)
print('2. the system modulo 4 has the stated unique solution exactly when (*) holds, on all 120 placements:', ok)
ok_all &= ok

# 3. the ten orbit representatives
def multilinear(f):
    """coefficients of f(v1, v2) on 1, v1, v2, v1 v2 (exact, by averaging over the four sign pairs)"""
    out = {}
    for J in ((), (0,), (1,), (0, 1)):
        s = Fraction(0)
        for v in itertools.product([1, -1], repeat=2):
            m = 1
            for j in J: m *= v[j]
            s += f(v) * m
        out[J] = s / 4
    return out
def fmt(co):
    names = {(): '1', (0,): 'v1', (1,): 'v2', (0, 1): 'v1 v2'}
    terms = []
    for J in ((0, 1), (0,), (1,), ()):
        cf = co[J]
        if cf == 0: continue
        assert cf.denominator == 1
        cf = int(cf)
        if J == ():
            terms.append('%+d' % cf)
        else:
            terms.append(('+' if cf > 0 else '-') + ('' if abs(cf) == 1 else str(abs(cf))) + names[J])
    s = ' '.join(terms) if terms else '0'
    return s[1:] if s.startswith('+') else s

print('3. the ten orbit representatives (values at places 1..6):')
closing = []
for t, size in placement_orbits(TY, p):
    A, P3, P4, P5, EA, d, e35 = invariants(t)
    star = (e35 + EA + d[3] + d[4] + d[5]) % 2 == 0
    print('   %s (orbit %d): A = %s, P3 = %d, P4 = %d, P5 = %d; E(A) = %d, d3 = %d, d4 = %d, d5 = %d, [35] = %d; (*) %s' % (
        t, size, [a + 1 for a in A], P3 + 1, P4 + 1, P5 + 1, EA, d[3], d[4], d[5], e35, 'holds' if star else 'fails'))
    if not star:
        continue
    lam = (EA + d[4]) % 2
    b3, b4, b5, sA = (1 + d[4]) % 2, (1 + EA + d[3] + e35) % 2, (1 + EA + d[3] + d[4]) % 2, e35
    piA = (-1) ** sA
    def alpha_of(v):
        al = [0] * 6
        al[P3], al[P4], al[P5] = (-1) ** b3, (-1) ** b4, (-1) ** b5
        al[A[0]], al[A[1]], al[A[2]] = v[0], v[1], piA * v[0] * v[1]
        return tuple(al)
    print('       lambda = %d (y = %d mod 4); alpha at P3, P4, P5 = %s, %s, %s; product over A = %+d' % (
        lam, 1 + 2 * lam, sg((-1) ** b3), sg((-1) ** b4), sg((-1) ** b5), piA))
    polys = {}
    for c in (1, 2, 3, 4, 5):
        co = multilinear(lambda v, c=c: classsums(t, alpha_of(v), p)[c])
        polys[c] = co
        print('       M(%d) = %s   (chi(%d) = %+d)' % (c, fmt(co), c, CHI[c]))
    # the polynomials reproduce the class sums (by construction of the multilinear expansion; checked anyway)
    for v in itertools.product([1, -1], repeat=2):
        M = classsums(t, alpha_of(v), p)
        for c in (1, 2, 3, 4, 5):
            co = polys[c]
            valp = co[()] + co[(0,)] * v[0] + co[(1,)] * v[1] + co[(0, 1)] * v[0] * v[1]
            ok_all &= (valp == M[c])
        y = M[1]
        need24 = (M[2] + M[4] == 0)
        full = all(M[c] == y * CHI[c] for c in range(1, p)) and y in (1, -1, 3, -3) and M[0] == 0
        prof = profile(alpha_of(v))
        tail = {(-1, 1): 'Ga', (1, -1): 'Gb'}[prof]
        print('         (v1, v2) = (%+d, %+d): alpha = %s (%s), M(1..5) = %s, M(2)+M(4) = %d%s' % (
            v[0], v[1], sgs(alpha_of(v)), tail, [M[c] for c in range(1, 6)], M[2] + M[4],
            ', CLOSES, y = %d' % y if full else ''))
        if full:
            closing.append((t, size, tail, alpha_of(v), y))

# 4. consistency (not part of the proof)
brute = []
for t, size in placement_orbits(TY, p):
    for tail in ('Ga', 'Gb'):
        for al in ALPHAS[tail]:
            if pattern(classsums(t, al, p), p, tail):
                brute.append((t, size, tail, al))
ok = sorted(brute) == sorted((t, size, tail, al) for (t, size, tail, al, y) in closing)
print('4. consistency: the full class-sum search at the 10 representatives finds the same closing data:', ok)
ok_all &= ok
for t, size, tail, al, y in closing:
    print('   closes: %s (orbit %d, free under D6) %s %s, y = %d, kappa %d' % (t, size, tail, sgs(al), y, 11 * y * y))
    print('   words: 5 scaling images of the type x %d placements x 1 sign datum x 4 sign vectors eps = %d,'
          ' %d for each of Ga and Gb (the parity-exchanging half of D6 exchanges the two tails)' % (size, 5 * size * 4, 5 * size * 4 // 2))
print('ALL HOLD:', ok_all)
