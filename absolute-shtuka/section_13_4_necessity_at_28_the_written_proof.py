"""section_13_4_necessity_at_28_the_written_proof.py -- level 28 (p = 7), type {1,1,2,2,3,3}: the written proof through Lemma N.12 (Proposition N.15).

Written 24 December 2026.  Run: python3 section_13_4_necessity_at_28_the_written_proof.py > outputs/section_13_4_necessity_at_28_the_written_proof.out.txt
Builds on section_13_4_library_the_hexagon_form_of_the_two_axis_class_sums.py (class sums M(c), called N(c) there) and on the class lists of Theorem N.9.
P, Q, R are the pairs of places carrying 1, 2, 3; sigma_X = the sum of the bits of alpha over the pair X, and
pi_X = (-1)^sigma_X the product of alpha over X.  #XX = 1 when the two places of X are adjacent; #XY = the number of
hexagon edges joining X and Y; delta = #PQ (mod 2).

Pinned, all exact:
  - on all 90 placements: n_0 = n_1 = sigma_P + sigma_Q + sigma_R, n_3 = sigma_Q + sigma_R, n_5 = sigma_P + sigma_R
    (the bit coefficients of the class parities, which depend only on the pair sums), and
    e_0 = #PP + #QQ + #RR + #PQ, e_1 = #PP + #PQ + #PR + #QR, e_3 = #PP + #RR + #QR, e_5 = #PR, which with
    #PQ = #PR = #QR = #PP + #QQ + #RR (mod 2) are e_0 = 0, e_1 = #PP + delta, e_3 = #PP + #RR + delta, e_5 = delta;
  - hence (Lemma N.12) a closing sign datum has, for tails I and Gc,
        pi_P = (-1)^#RR, pi_Q = (-1)^#PP, pi_R = pi_P pi_Q, and a = 1 + 2 e_1 (mod 4),
    and for tails Ga and Gb the three products reversed, with y = 3 + 2 e_1 (mod 4); checked on all 90 placements
    over all values of the unknowns;
  - at the five orbit representatives, with u_X the sign at the first place of X and pi_X u_X at the second, the class
    sums M(0), M(1), M(3), M(5) are the polynomials printed below (checked at all eight (u_P, u_Q, u_R));
  - the closing conditions (M(1) = M(3) = M(5) = a with the patterns of Lemma N.4 for I and Gc; M(1) = y = -M(3) =
    -M(5) for Ga and Gb) leave exactly the sign data printed, which are the rows of Theorem N.9's table;
  - consistency (not part of the proof): the full class-sum search at the five representatives finds the same closing
    data, and the counts are 72 words for I, 360 for Gc, and 576 for Ga and Gb together from this type (with the
    144 from type u.{1,1,1,1,1,2}, 720 = 360 + 360).
"""
import sys, os, itertools, collections
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from section_13_4_library_the_hexagon_form_of_the_two_axis_class_sums import ALPHAS, SIG, X6, E, EDGES, val, classsums, placement_orbits, chi, pattern, profile

p = 7
TY = (1, 1, 2, 2, 3, 3)
CHI = {c: chi(c, p) for c in range(p)}
def adj(i, j): return (i - j) % 6 in (1, 5)
def sg(v): return '+' if v == 1 else '-'
def sgs(al): return ''.join(sg(v) for v in al)
ok_all = True

def pairs_of(t):
    return {X: [k for k in range(6) if t[k] == v] for X, v in (('P', 1), ('Q', 2), ('R', 3))}
def edgecounts(t):
    lab = {1: 'P', 2: 'Q', 3: 'R'}
    cnt = collections.Counter()
    for a, b in EDGES:
        cnt[''.join(sorted(lab[t[a]] + lab[t[b]]))] += 1
    return cnt
def classes(t):
    C = collections.defaultdict(list)
    for x in X6:
        C[val(t, x, p)].append(x)
    return C

# 1. the coefficients and the edge parities
ok = True
for t in sorted(set(itertools.permutations(TY))):
    X = pairs_of(t); C = classes(t); cnt = edgecounts(t)
    PP, QQ, RR = cnt['PP'] % 2, cnt['QQ'] % 2, cnt['RR'] % 2
    PQ, PR, QR = cnt['PQ'] % 2, cnt['PR'] % 2, cnt['QR'] % 2
    ok &= (PQ == PR == QR)
    delta = PQ
    n = {c: [sum(x[k] for x in C[c]) % 2 for k in range(6)] for c in (0, 1, 3, 5)}
    e = {c: sum(E(x) for x in C[c]) % 2 for c in (0, 1, 3, 5)}
    ind = {Y: [1 if k in X[Y] else 0 for k in range(6)] for Y in 'PQR'}
    def vecsum(*Ys): return [sum(ind[Y][k] for Y in Ys) % 2 for k in range(6)]
    ok &= (n[0] == vecsum('P', 'Q', 'R') and n[1] == vecsum('P', 'Q', 'R') and n[3] == vecsum('Q', 'R') and n[5] == vecsum('P', 'R'))
    ok &= (e[0] == 0 and e[1] == (PP + delta) % 2 and e[3] == (PP + RR + delta) % 2 and e[5] == delta)
    # the same parities before the reduction by #PQ = #PR = #QR
    ok &= (e[0] == (PP + QQ + RR + PQ) % 2 and e[1] == (PP + PQ + PR + QR) % 2 and e[3] == (PP + RR + QR) % 2 and e[5] == PR)
    ok &= ((PP + QQ + RR) % 2 == delta)
print('1. coefficients n_0 = n_1 = sP+sQ+sR, n_3 = sQ+sR, n_5 = sP+sR; e_0 = #PP+#QQ+#RR+#PQ, e_1 = #PP+#PQ+#PR+#QR,'
      ' e_3 = #PP+#RR+#QR, e_5 = #PR; #PQ = #PR = #QR = #PP+#QQ+#RR (mod 2); hence e_0 = 0, e_1 = #PP+delta,'
      ' e_3 = #PP+#RR+delta, e_5 = delta; on all 90 placements:', ok)
ok_all &= ok

# 2. the solution of the conditions modulo 4
ok = True
for t in sorted(set(itertools.permutations(TY))):
    cnt = edgecounts(t)
    PP, RR, delta = cnt['PP'] % 2, cnt['RR'] % 2, cnt['PQ'] % 2
    e0, e1, e3, e5 = 0, (PP + delta) % 2, (PP + RR + delta) % 2, delta
    for fam in ('I/Gc', 'Ga/Gb'):
        tot = 0 if fam == 'I/Gc' else 1
        sols = []
        for sP, sQ, sR, lam in itertools.product([0, 1], repeat=4):
            if (sP + sQ + sR) % 2 != tot:
                continue
            L0, L1, L3, L5 = (tot + e0) % 2, (tot + e1) % 2, (sQ + sR + e3) % 2, (sP + sR + e5) % 2
            if fam == 'I/Gc':
                good = (L0 == 0 and L1 == lam and L3 == lam and L5 == lam)
            else:
                good = (L0 == 1 and L1 == lam and L3 == (1 + lam) % 2 and L5 == (1 + lam) % 2)
            if good:
                sols.append((sP, sQ, sR, lam))
        if fam == 'I/Gc':
            pred = [(RR, PP, (RR + PP) % 2, e1)]
        else:
            pred = [((1 + RR) % 2, (1 + PP) % 2, (1 + RR + PP) % 2, (1 + e1) % 2)]
        ok &= (sols == pred)
print('2. the conditions modulo 4 force the stated pair products, on all 90 placements, both families:', ok)
ok_all &= ok

# 3. the five orbit representatives
def multilinear(f):
    out = {}
    for J in [(), (0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)]:
        s = Fraction(0)
        for u in itertools.product([1, -1], repeat=3):
            m = 1
            for j in J: m *= u[j]
            s += f(u) * m
        out[J] = s / 8
    return out
NAMES = {(): '1', (0,): 'uP', (1,): 'uQ', (2,): 'uR', (0, 1): 'uP uQ', (0, 2): 'uP uR', (1, 2): 'uQ uR', (0, 1, 2): 'uP uQ uR'}
def fmt(co):
    terms = []
    for J in [(0, 1, 2), (0, 1), (0, 2), (1, 2), (0,), (1,), (2,), ()]:
        cf = co[J]
        if cf == 0: continue
        assert cf.denominator == 1
        cf = int(cf)
        if J == ():
            terms.append('%+d' % cf)
        else:
            terms.append(('+' if cf > 0 else '-') + ('' if abs(cf) == 1 else str(abs(cf))) + NAMES[J])
    s = ' '.join(terms) if terms else '0'
    return s[1:] if s.startswith('+') else s

PATTERNS_I = [((10, 1), 1), ((10, 1), -1), ((-2, 3), 1), ((-2, 3), -1)]   # (b; a) times nu
print('3. the five orbit representatives (values at places 1..6):')
closing = []
for t, size in placement_orbits(TY, p):
    X = pairs_of(t); cnt = edgecounts(t)
    PP, QQ, RR, delta = cnt['PP'] % 2, cnt['QQ'] % 2, cnt['RR'] % 2, cnt['PQ'] % 2
    e1 = (PP + delta) % 2
    print('   %s (orbit %d): P = %s, Q = %s, R = %s; #PP = %d, #QQ = %d, #RR = %d, delta = %d, e1 = %d' % (
        t, size, [k + 1 for k in X['P']], [k + 1 for k in X['Q']], [k + 1 for k in X['R']], PP, QQ, RR, delta, e1))
    for fam in ('I/Gc', 'Ga/Gb'):
        if fam == 'I/Gc':
            piv = {'P': (-1) ** RR, 'Q': (-1) ** PP, 'R': (-1) ** (RR + PP)}
        else:
            piv = {'P': -(-1) ** RR, 'Q': -(-1) ** PP, 'R': -(-1) ** (RR + PP)}
        def alpha_of(u):
            al = [0] * 6
            for i, Y in enumerate('PQR'):
                al[X[Y][0]] = u[i]; al[X[Y][1]] = piv[Y] * u[i]
            return tuple(al)
        print('       %s: pi_P, pi_Q, pi_R = %+d, %+d, %+d' % (fam, piv['P'], piv['Q'], piv['R']))
        polys = {c: multilinear(lambda u, c=c: classsums(t, alpha_of(u), p)[c]) for c in (0, 1, 3, 5)}
        for c in (0, 1, 3, 5):
            print('           M(%d) = %s' % (c, fmt(polys[c])))
        for u in itertools.product([1, -1], repeat=3):
            al = alpha_of(u)
            M = classsums(t, al, p)
            for c in (0, 1, 3, 5):
                co = polys[c]
                v = sum(co[J] * (1 if not J else (u[J[0]] if len(J) == 1 else (u[J[0]] * u[J[1]] if len(J) == 2 else u[0] * u[1] * u[2]))) for J in co)
                ok_all &= (v == M[c])
            prof = profile(al)
            tail = {(1, 1): 'I', (-1, -1): 'Gc', (-1, 1): 'Ga', (1, -1): 'Gb'}[prof]
            verdict = ''
            if tail == 'I':
                nu_tot = sum(M[c] for c in range(p)) // 16
                for (b, a), nu in PATTERNS_I:
                    if nu == nu_tot and M[0] == nu * b and M[1] == M[3] == M[5] == nu * a:
                        verdict = 'CLOSES, (b; a) = (%d; %d), nu = %d, kappa %d' % (nu * b, nu * a, nu, (nu * b - nu * a) ** 2)
            elif tail == 'Gc':
                a = M[1]
                if a in (1, -1) and M[0] == -6 * a and M[3] == a and M[5] == a:
                    verdict = 'CLOSES, a = %d, (-6a; a), kappa 49' % a
            else:
                y = M[1]
                if M[3] == -y and M[5] == -y and y in (1, -1, 3, -3, 5, -5):
                    verdict = 'CLOSES, y = %d, kappa %d' % (y, 7 * y * y)
            if verdict:
                closing.append((t, size, tail, al))
            print('           (uP, uQ, uR) = (%+d, %+d, %+d): alpha = %s (%s), M(0), M(1), M(3), M(5) = %d, %d, %d, %d %s' % (
                u[0], u[1], u[2], sgs(al), tail, M[0], M[1], M[3], M[5], verdict))

# 4. consistency (not part of the proof)
brute = []
for t, size in placement_orbits(TY, p):
    for tail in ('I', 'Gc', 'Ga', 'Gb'):
        for al in ALPHAS[tail]:
            if pattern(classsums(t, al, p), p, tail):
                brute.append((t, size, tail, al))
ok = sorted(brute) == sorted(closing)
print('4. consistency: the full class-sum search at the five representatives finds the same closing data:', ok)
ok_all &= ok
cnt = collections.Counter()
for t, size, tail, al in closing:
    cnt['Ga/Gb' if tail in ('Ga', 'Gb') else tail] += size
print('   closing (placement, sign datum) pairs over all 90 placements:', dict(cnt),
      '; words (x 4 sign vectors eps):', {k: 4 * v for k, v in cnt.items()})
print('ALL HOLD:', ok_all)
