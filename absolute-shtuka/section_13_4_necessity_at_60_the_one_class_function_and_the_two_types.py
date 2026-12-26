"""section_13_4_necessity_at_60_the_one_class_function_and_the_two_types.py -- level 60 (n = 15) beyond the parity cut, by hand down to
printed certificates: one class function on Z/5, two types of words, the reality conditions (24 December 2026).

Builds on: section_13_4_library_the_two_axis_words_by_the_closed_form_of_the_weights.py (T_float), imported, not modified; the enumerated closing sets C_G(15), read only;
the paragraph "Necessity at 60 is read from one class function on Z/5" of subsection 13.4.

Notation.  Every entry is normalized to beta'_k = 1 (mod 3) by Lemma 2 (flip x_k where beta_k = 2 mod 3), with the
sign vector s = (-1)^(L_G + M x).  For a set J of places, w(J) = (-1)^E(J) s_J with E(J) the number of hexagon edges
inside J, r(J) = 2 sum_k (2 J_k - 1) beta'_k (mod 5), X_h(r) = sum of w(J) over |J| = h (mod 3) and r(J) = r, and
A = X_0 - X_2, B = X_1 - X_2, class functions on Z/5.  Places are printed 1..6.

Pinned, all exact unless stated:
  - Lemma 60.1: T = c (A + zeta_3 B) with c in {+-1, +-i}: checked in floating point on every parity-allowed word;
  - Lemma 60.2: B(r) = A(r) - Ps A(-r) as class functions, and a parity-allowed word closes exactly when A is in Q
    (A(1) = A(2) = A(3) = A(4)) or in Q sqrt5 (A(1) = A(4), A(2) = A(3), A(1) + A(2) = 2 A(0)): on all 4 x 17,920
    parity-allowed words, against the enumerated C_G(15);
  - Lemma 60.3: every parity-allowed word is a scaling of type X (classes 8,2,2,1,1,1: beta' = 7 at z, 13 on D, 1 on R)
    or of type Y (classes 1,1,1,4,4,4: beta' = 1 on P, 4 on Q);
  - Lemma 60.4: the formulas for A(0..4) through the class sums R_(a,b) (type Y) and R_(0,delta,t) (type X), on all
    20 + 60 placements and all 64 sign vectors;
  - Lemma 60.5 (type Y): A is never real with Ps = -1; with Ps = +1 it is real exactly when m_P = m_Q and
    R_(2,0) = R_(0,2); E(P) = E(Q) for every split; R_(2,0) lies in {3, -1} or {-3, 1} by the parity of E(P);
  - Lemma 60.6 (type X): A real forces s_R = (-1)^([D adj] + E(D,R)) and [D adj] = E(R) + (1 - Ps)/2 (mod 2); for
    Ps = +1, condition (a) is sigma_R = s_R (u1 u2 - u1 - u2), u_x = (-1)^(E(R) + E(x,R)) s_x;
  - Lemma 60.7: N(s) = sum_r A(r) depends on s alone; in the branch Q sqrt5, N(s) = 5 A(0);
  - the certificates: type Y, the 44 real sign vectors of the three shapes, with A(0), A(1), A(2) and the verdict;
    type X, the 30 + 48 candidates left by Lemma 60.6 with their two reality values, and the 12 real ones with A;
  - the closing representatives, moved by the dihedral group and the four scalings, give exactly the enumerated C_G(15):
    288, 96, 96 and 432 words.
"""
import sys, os, itertools, cmath
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_13_4_library_the_two_axis_words_by_the_closed_form_of_the_weights import T_float

n = 15
OP4 = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'section_13_4_the_closing_two_axis_words_at_the_odd_levels')
EDGES = {frozenset((k, (k + 1) % 6)) for k in range(6)}
SUBSETS = list(itertools.product((0, 1), repeat=6))
EPS = {0: 1, 1: 0, 2: -1}
LT = {'I': (0, 0, 0, 0, 0, 0), 'Ga': (1, 0, 0, 0, 0, 0), 'Gb': (0, 0, 0, 0, 0, 1), 'Gc': (1, 0, 0, 0, 0, 1)}
UNITS = [u for u in range(1, 15) if u % 3 and u % 5]
CLASS = {1: 0, 14: 0, 2: 1, 13: 1, 4: 2, 11: 2, 8: 3, 7: 3}
sg = lambda v: '+' if v == 1 else '-'
sv = lambda s: ''.join(sg(v) for v in s)


def E(X):
    return sum(1 for p in itertools.combinations(sorted(X), 2) if frozenset(p) in EDGES)


def tail_of(s):
    odd = sum(1 for k in (0, 2, 4) if s[k] == -1) % 2
    even = sum(1 for k in (1, 3, 5) if s[k] == -1) % 2
    return {(0, 0): 'I', (1, 0): 'Ga', (0, 1): 'Gb', (1, 1): 'Gc'}[(odd, even)]


def prod(v):
    p = 1
    for x in v:
        p *= x
    return p


def w(J, s):
    m = (-1) ** E([k for k in range(6) if J[k]])
    for k in range(6):
        if J[k]:
            m *= s[k]
    return m


def normalize(beta, tail):
    x = [0 if b % 3 == 1 else 1 for b in beta]
    bp = tuple(b if b % 3 == 1 else (-b) % 15 for b in beta)
    L = [(LT[tail][k] + x[(k - 1) % 6] + x[(k + 1) % 6]) % 2 for k in range(6)]
    return bp, tuple(-1 if v else 1 for v in L)


def words_of(bp, s):
    """The four words with normalized pair (bp, s): beta = bp with the flips x, M x = L + L_G."""
    tail = tail_of(s)
    L = [0 if v == 1 else 1 for v in s]
    out = []
    for x in itertools.product((0, 1), repeat=6):
        if all((LT[tail][k] + x[(k - 1) % 6] + x[(k + 1) % 6]) % 2 == L[k] for k in range(6)):
            out.append(tuple((-b) % 15 if x[k] else b for k, b in enumerate(bp)))
    assert len(out) == 4
    return tail, out


def classfun(bp, s):
    X = [[0] * 5 for _ in range(3)]
    for J in SUBSETS:
        r = (2 * sum((2 * J[k] - 1) * bp[k] for k in range(6))) % 5
        X[sum(J) % 3][r] += w(J, s)
    return [X[0][r] - X[2][r] for r in range(5)], [X[1][r] - X[2][r] for r in range(5)]


def is_rat(A):
    return A[1] == A[2] == A[3] == A[4]


def is_real(A):
    return A[1] == A[4] and A[2] == A[3]


def is_s5(A):
    return is_real(A) and A[1] + A[2] == 2 * A[0] and A[1] != A[2]


def closes(A):
    return is_rat(A) or is_s5(A)


def load(t):
    return {tuple(map(int, l.split())) for l in open(os.path.join(OP4, 'C_%s_%d.txt' % (t, n))) if l.strip()}


def RY(P, a, b, s):
    tot = 0
    for J in SUBSETS:
        if sum(J[k] for k in P) == a and sum(J) - sum(J[k] for k in P) == b:
            tot += w(J, s)
    return tot


def RX(z, D, R, dl, tl, s):
    tot = 0
    for J in SUBSETS:
        if J[z] == 0 and sum(J[k] for k in D) == dl and sum(J[k] for k in R) == tl:
            tot += w(J, s)
    return tot


def bp_Y(P):
    return tuple(1 if k in P else 4 for k in range(6))


def bp_X(z, D):
    return tuple(7 if k == z else (13 if k in D else 1) for k in range(6))


def main():
    out = []
    ok = True
    signs = list(itertools.product((1, -1), repeat=6))
    # Lemmas 60.1-60.3 on every parity-allowed word
    zeta3, zeta5 = cmath.exp(2j * cmath.pi / 3), cmath.exp(2j * cmath.pi / 5)
    typecounts = {(3, 2, 0, 1), (1, 3, 2, 0), (0, 1, 3, 2), (2, 0, 1, 3), (3, 0, 3, 0), (0, 3, 0, 3)}
    for tail in ('I', 'Ga', 'Gb', 'Gc'):
        op4 = load(tail)
        nwords = bad_split = bad_B = bad_crit = bad_type = 0
        for beta in itertools.product(UNITS, repeat=6):
            if sum(2 ** CLASS[b] for b in beta) % 15:
                continue
            nwords += 1
            cnt = [0] * 4
            for b in beta:
                cnt[CLASS[b]] += 1
            if tuple(cnt) not in typecounts:
                bad_type += 1
            bp, s = normalize(beta, tail)
            A, B = classfun(bp, s)
            Ps = prod(s)
            if any(B[r] != A[r] - Ps * A[(-r) % 5] for r in range(5)):
                bad_B += 1
            U = sum(A[r] * zeta5 ** r for r in range(5)) + zeta3 * sum(B[r] * zeta5 ** r for r in range(5))
            T = T_float(beta, n, tail)
            if min(abs(T - c * U) for c in (1, -1, 1j, -1j)) > 1e-9:
                bad_split += 1
            if closes(A) != (beta in op4):
                bad_crit += 1
        out.append("tail %s: %d parity-allowed words; type failures %d; T = c(A + zeta3 B) fails %d; B = A - Ps A(-.) "
                   "fails %d; closing <=> A in Q or Q sqrt5 fails %d" % (tail, nwords, bad_type, bad_split, bad_B, bad_crit))
        ok = ok and nwords == 17920 and bad_type == bad_split == bad_B == bad_crit == 0
    # Lemma 60.4, type Y
    bad = 0
    for P in itertools.combinations(range(6), 3):
        for s in signs:
            A, _ = classfun(bp_Y(P), s)
            Ps = prod(s)
            R = {ab: RY(P, ab[0], ab[1], s) for ab in itertools.product(range(4), repeat=2)}
            F = [1 + Ps - R[(1, 1)], R[(1, 2)] - Ps * R[(1, 0)], R[(3, 0)] - R[(0, 2)], Ps * R[(3, 0)] - R[(2, 0)],
                 Ps * (R[(1, 2)] - R[(0, 1)])]
            bad += F != A
    out.append("Lemma 60.4, type Y: A(0..4) = (1 + Ps - R11, R12 - Ps R10, R30 - R02, Ps R30 - R20, Ps (R12 - R01)) "
               "fails on %d of %d" % (bad, 20 * 64))
    ok = ok and bad == 0
    # Lemma 60.4, type X
    bad = 0
    placementsX = [(z, D) for z in range(6) for D in itertools.combinations([k for k in range(6) if k != z], 2)]
    for z, D in placementsX:
        R_ = tuple(k for k in range(6) if k != z and k not in D)
        for s in signs:
            A, _ = classfun(bp_X(z, D), s)
            Ps = prod(s)
            Rx = lambda dl, tl: RX(z, D, R_, dl, tl, s)
            F = [(1 + Ps) * Rx(0, 3) - Ps * (Rx(2, 2) + Rx(1, 0)), -Rx(0, 2) + Rx(2, 1),
                 -Rx(2, 0) + Ps * Rx(1, 2) + Ps, 1 + Rx(1, 2) - Ps * Rx(1, 3) - Ps * Rx(0, 1),
                 -Rx(1, 1) - Ps * s[z] + Ps * Rx(2, 1)]
            bad += F != A
    out.append("Lemma 60.4, type X: the five formulas through R_(0,delta,t) fail on %d of %d" % (bad, 60 * 64))
    ok = ok and bad == 0
    # Lemma 60.5, type Y
    bad = 0
    for P in itertools.combinations(range(6), 3):
        Q = tuple(k for k in range(6) if k not in P)
        if E(P) != E(Q):
            bad += 1
        for s in signs:
            A, _ = classfun(bp_Y(P), s)
            Ps = prod(s)
            r20, r02 = RY(P, 2, 0, s), RY(P, 0, 2, s)
            allowed = {3, -1} if E(P) % 2 == 0 else {-3, 1}
            if r20 not in allowed or r02 not in allowed:
                bad += 1
            mP = sum(1 for k in P if s[k] == -1)
            mQ = sum(1 for k in Q if s[k] == -1)
            if is_real(A) != (Ps == 1 and mP == mQ and r20 == r02):
                bad += 1
    out.append("Lemma 60.5, type Y: E(P) = E(Q), the values of R20 and R02, and A real <=> (Ps = +1, m_P = m_Q, "
               "R20 = R02): failures %d" % bad)
    ok = ok and bad == 0
    # Lemma 60.6, type X
    bad = 0
    for z, D in placementsX:
        R_ = tuple(k for k in range(6) if k != z and k not in D)
        adj = 1 if frozenset(D) in EDGES else 0
        EDR = sum(1 for x in D for y in R_ if frozenset((x, y)) in EDGES)
        c = {x: (-1) ** (E(R_) + sum(1 for y in R_ if frozenset((x, y)) in EDGES)) for x in D}
        sRf = (-1) ** (adj + EDR)
        for s in signs:
            A, _ = classfun(bp_X(z, D), s)
            Ps = prod(s)
            sR = prod(s[k] for k in R_)
            if is_real(A) and (sR != sRf or (adj - E(R_) - (1 - Ps) // 2) % 2):
                bad += 1
            if Ps == 1 and sR == sRf:
                u1, u2 = c[D[0]] * s[D[0]], c[D[1]] * s[D[1]]
                sigma = sum(s[k] for k in R_)
                if (A[2] == A[3]) != (sigma == sR * (u1 * u2 - u1 - u2)):
                    bad += 1
    out.append("Lemma 60.6, type X: the forced s_R, the placement parity, and the normal form of (a): failures %d" % bad)
    ok = ok and bad == 0
    # Lemma 60.7
    Ntab = {}
    bad = 0
    for s in signs:
        vals = set()
        for bp in [bp_Y(P) for P in itertools.combinations(range(6), 3)] + [bp_X(z, D) for z, D in placementsX]:
            A, _ = classfun(bp, s)
            vals.add(sum(A))
            if is_s5(A) and sum(A) != 5 * A[0]:
                bad += 1
        if len(vals) != 1:
            bad += 1
        Ntab[s] = vals.pop()
    out.append("Lemma 60.7: N(s) = sum A(r) independent of the placement, and N = 5 A(0) in the branch Q sqrt5: failures %d"
               % bad)
    for tail in ('I', 'Ga', 'Gb', 'Gc'):
        vs = [s for s in signs if tail_of(s) == tail]
        out.append("   tail %s: N(s) takes %s; N = 0 (mod 5) at %s"
                   % (tail, sorted(set(Ntab[s] for s in vs)), ' '.join(sv(s) for s in vs if Ntab[s] % 5 == 0)))
    ok = ok and bad == 0
    # certificates, type Y
    reps = []
    out.append("== Certificates, type Y (beta' = 1 on P, 4 on Q): the real sign vectors (Ps = +1, m_P = m_Q, R20 = R02)")
    expectY = {('consecutive', 'I'): 0, ('consecutive', 'Gc'): 2, ('alternating', 'I'): 0, ('alternating', 'Gc'): 3,
               ('pair and isolated', 'I'): 3, ('pair and isolated', 'Gc'): 1}
    nrowsY = 0
    for name, P in (('consecutive', (0, 1, 2)), ('alternating', (0, 2, 4)), ('pair and isolated', (0, 1, 3))):
        Q = tuple(k for k in range(6) if k not in P)
        out.append("   P = {%s} (%s)" % (','.join(str(k + 1) for k in P), name))
        cnt = {'I': 0, 'Gc': 0}
        for s in signs:
            if prod(s) != 1 or sum(1 for k in P if s[k] == -1) != sum(1 for k in Q if s[k] == -1) \
                    or RY(P, 2, 0, s) != RY(P, 0, 2, s):
                continue
            A, _ = classfun(bp_Y(P), s)
            assert is_real(A)
            verdict = 'CLOSES, A = %d' % (A[0] - A[1]) if is_rat(A) else (
                'CLOSES, A = %d sqrt5' % ((A[1] - A[2]) // 2) if is_s5(A) else '')
            if verdict:
                cnt[tail_of(s)] += 1
                reps.append((bp_Y(P), s))
            nrowsY += 1
            out.append("      s = %s  %-2s  A(0), A(1), A(2) = %3d %3d %3d  %s" % (sv(s), tail_of(s), A[0], A[1], A[2], verdict))
        for t in ('I', 'Gc'):
            ok = ok and cnt[t] == expectY[(name, t)]
    out.append("   rows %d" % nrowsY)
    ok = ok and nrowsY == 44
    # certificates, type X
    out.append("== Certificates, type X (z = place 1, beta' = 7 at z, 13 on D, 1 on R), after Lemma 60.6")
    nplus = nminus = nreal = 0
    for D in ((1, 2), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4)):
        z = 0
        R_ = tuple(k for k in range(6) if k != z and k not in D)
        adj = 1 if frozenset(D) in EDGES else 0
        EDR = sum(1 for x in D for y in R_ if frozenset((x, y)) in EDGES)
        sRf = (-1) ** (adj + EDR)
        Ps = 1 if (adj - E(R_)) % 2 == 0 else -1
        c = {x: (-1) ** (E(R_) + sum(1 for y in R_ if frozenset((x, y)) in EDGES)) for x in D}
        out.append("   D = {%s}, R = {%s}: [D adj] = %d, E(R) = %d, E(D,R) = %d; only Ps = %s; s_R = %s"
                   % (','.join(str(k + 1) for k in D), ','.join(str(k + 1) for k in R_), adj, E(R_), EDR, sg(Ps), sg(sRf)))
        for s in signs:
            if prod(s) != Ps or prod(s[k] for k in R_) != sRf:
                continue
            A, _ = classfun(bp_X(z, D), s)
            if Ps == 1:
                u1, u2 = c[D[0]] * s[D[0]], c[D[1]] * s[D[1]]
                if sum(s[k] for k in R_) != sRf * (u1 * u2 - u1 - u2):
                    continue
                nplus += 1
            else:
                nminus += 1
            real = is_real(A)
            verdict = ''
            if real:
                nreal += 1
                verdict = 'real; A(0..4) = %s' % ' '.join('%d' % x for x in A)
                if closes(A):
                    verdict += '; CLOSES, A = %s' % ('%d' % (A[0] - A[1]) if is_rat(A) else '%d sqrt5' % ((A[1] - A[2]) // 2))
                    reps.append((bp_X(z, D), s))
            out.append("      s = %s  %-2s  A(2) - A(3) = %3d  A(1) - A(4) = %3d  %s"
                       % (sv(s), tail_of(s), A[2] - A[3], A[1] - A[4], verdict))
    out.append("   rows: %d with Ps = +1 (after the normal form of (a)), %d with Ps = -1; real %d" % (nplus, nminus, nreal))
    ok = ok and (nplus, nminus, nreal) == (30, 48, 12)
    # expansion by the dihedral group and the scalings; comparison with the enumerated sets
    D6 = []
    for rot in range(6):
        for refl in (False, True):
            D6.append([((-k if refl else k) + rot) % 6 for k in range(6)])
    closing_pairs = set()
    for bp, s in reps:
        for g in D6:
            bp2, s2 = [None] * 6, [None] * 6
            for k in range(6):
                bp2[g[k]], s2[g[k]] = bp[k], s[k]
            for u in (1, 2, 4, 8):
                b3 = [(u * b) % 15 for b in bp2]
                b3 = tuple(b if b % 3 == 1 else (-b) % 15 for b in b3)
                closing_pairs.add((b3, tuple(s2)))
    words = {t: set() for t in ('I', 'Ga', 'Gb', 'Gc')}
    for bp, s in closing_pairs:
        t, ws = words_of(bp, s)
        words[t] |= set(ws)
    for t in ('I', 'Ga', 'Gb', 'Gc'):
        op4 = load(t)
        out.append("tail %s: %d closing words, from the %d closing representatives of all tails; equal to the enumerated "
                   "C_%s(15) (%d words): %s" % (t, len(words[t]), len(reps), t, len(op4), words[t] == op4))
        ok = ok and words[t] == op4
    out.append("all checks passed" if ok else "A CHECK FAILED")
    return out


if __name__ == '__main__':
    print("\n".join(main()))
