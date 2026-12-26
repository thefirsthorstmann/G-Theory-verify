"""section_13_4_necessity_at_84_and_60_the_lemmas_that_replace_the_tables.py -- the lemmas that replace most of the printed tables
at 84 (the 36 rows left by Lemmas 21.3 and 21.7) and at 60 (the 30 type-X rows with Ps = +1 and the 44 type-Y rows), and
the tables that remain, printed row by row so that each row can be checked by hand (24 December 2026).

Builds on the paragraph "Necessity at 84 is read from one class function on Z/7" of subsection 13.4 (Lemmas 21.1 to 21.8)
and on the paragraph "Necessity at 60 is read from one class function on Z/5" of subsection 13.4 (Lemmas 60.1 to 60.8).  Self-contained: every
class function is rebuilt here from its definition.

Pinned, all exact:
  - the sum function.  N(s) = sum_r A(r) depends on s alone: at 84, N = 1 + Ps + e3 - e1 - Ps e2, at 60,
    N = 1 - e2 + e3 - e5 + e6, with e_h the sums of (-1)^E(J) s_J over the h-sets J of places; the two agree for Ps = +1
    and are opposite for Ps = -1; e2 = (e1^2 - 6)/2 - 2 E_s with E_s = sum_k s_k s_(k+1); thirteen dihedral orbits;
  - level 84, Lemma 21.9: kappa_Q kappa_N = (-1)^(number of the value pairs {x, -x} that lie on hexagon edges), so the
    rational branch is the pairing types AAA (48 placements), AEE (144) and ADD (144), the character branch DDE (288)
    and EEE (96);
  - Lemma 21.10: on AAA and AEE the value involution iota is a dihedral symmetry; the two candidates with Ps = +1 are
    constant on every value pair and have A(-r) = A(r); the two with Ps = -1 are opposite on every value pair and have
    A_(-s)(r) = A_s(r) at -r;
  - Lemma 21.11 (the sum rule): every rational closing pair has 6 alpha = N - A(0) with alpha = 1 + kappa Ps (mod 4),
    every character closing pair has N = 7 A(0);
  - Lemma 21.12: no candidate with Ps = -1 on an AAA or AEE placement closes (closed forms A(0) = -3, 1 and
    N = -3 - 2 E_s; one certificate of two pair terms on the orbit of 125643);
  - Lemma 21.13: on AAA and AEE with Ps = +1, closed forms of N and A(0) in the signs p, q, r of the value pairs; the
    sum rule leaves exactly the closing candidates, and on AAA in addition the 72 candidates of the orbit of 123654;
  - the table that remains at 84: 14 rows (8 on ADD, 2 on 123654, 4 in the character branch), each decided by two
    six-term sums, or closing; the six terms of A(r) are printed in the order of Lemma 21.5: the three triples of sum r
    (lexicographic), the singleton -a_r, and the two pairs of sum -r (lexicographic) times -Ps; the four rows that pass
    every lemma above have a "shadow", a closing class function with the same A(0), the same N, the same residues mod 4
    and the same pair relation B;
  - level 60, type X, Ps = +1, Lemma 60.9: A(1) - A(4) = s_x1 alpha_x1 + s_x2 alpha_x2 + s_x1 s_x2 s_R - R_(0,2), with
    alpha_x = sum over R of (-1)^[x~y] s_y; on the 30 rows it vanishes on 0, 5 and 4 rows (D = {2,6}, {3,4}, {3,5});
    of the 9 real rows Lemma 60.7 removes 4, one closes, and 4 fail N - A(0) = 4 A(1);
  - level 60, type Y, Lemma 60.10: A is real iff sigma_P = sigma_Q and Y_P = Y_Q; then A(0) = 2 - sigma^2 + 2X,
    A(2) = e(P) s_P - (sigma^2 - 3)/2 + 2 Y_Q, N = A(0) + 2A(1) + 2A(2), and a real row closes iff N = 5 A(0) or
    N = A(0) + 4 A(2); the branch Q sqrt5 occurs only on the orbit ++-++- with X = -2 and on ++---- with X = 0.
READING, open (may or may not be physics in terms of our current understanding): none; these are statements about
cyclotomic sums.
"""
import sys, itertools, collections
sys.dont_write_bytecode = True

HEX = {frozenset((k, (k + 1) % 6)) for k in range(6)}
SUBSETS = list(itertools.product((0, 1), repeat=6))
SIGNS = list(itertools.product((1, -1), repeat=6))
CHI = {1: 1, 2: 1, 4: 1, 3: -1, 5: -1, 6: -1}
Q7, N7 = (1, 2, 4), (3, 5, 6)


def prod(v):
    p = 1
    for x in v:
        p *= x
    return p


def sv(s):
    return ''.join('+' if x > 0 else '-' for x in s)


def tail(s):
    o, e = sum(s[k] < 0 for k in (0, 2, 4)) % 2, sum(s[k] < 0 for k in (1, 3, 5)) % 2
    return {(0, 0): 'I', (1, 0): 'Ga', (0, 1): 'Gb', (1, 1): 'Gc'}[(o, e)]


def E(X):
    return sum(1 for p in itertools.combinations(sorted(X), 2) if frozenset(p) in HEX)


def adj(a, b):
    return frozenset((a, b)) in HEX


def dihedral(s):
    return {tuple(s[((-k if f else k) + r) % 6] for k in range(6)) for r in range(6) for f in (False, True)}


# ------------------------------------------------------------------ the sum function
def esym(s):
    e = [0] * 7
    for J in SUBSETS:
        X = [k for k in range(6) if J[k]]
        e[len(X)] += (-1) ** E(X) * prod(s[k] for k in X)
    return e


def N84(s):
    e, P = esym(s), prod(s)
    return 1 + P + e[3] - e[1] - P * e[2]


def N60(s):
    e = esym(s)
    return 1 - e[2] + e[3] - e[5] + e[6]


def Es(s):
    return sum(s[k] * s[(k + 1) % 6] for k in range(6))


# ------------------------------------------------------------------ level 84
TR = {r: [V for V in itertools.combinations(range(1, 7), 3) if sum(V) % 7 == r] for r in range(7)}
PR = {r: [U for U in itertools.combinations(range(1, 7), 2) if sum(U) % 7 == r] for r in range(7)}


def terms84(d, s):
    edges = {frozenset((d[k], d[(k + 1) % 6])) for k in range(6)}
    pos = {d[k]: k for k in range(6)}
    a = {v: s[pos[v]] for v in range(1, 7)}
    Ps = prod(s)

    def w(X):
        return (-1) ** sum(1 for p in itertools.combinations(X, 2) if frozenset(p) in edges) * prod(a[v] for v in X)
    T = {0: [1, Ps, w((1, 2, 4)), w((3, 5, 6))] + [-Ps * w(U) for U in PR[0]]}
    for r in range(1, 7):
        T[r] = [w(V) for V in TR[r]] + [-a[r]] + [-Ps * w(U) for U in PR[(-r) % 7]]
    return T, a, Ps, w


def A84(d, s):
    T = terms84(d, s)[0]
    return [sum(T[r]) for r in range(7)]


def B84(d, s):
    """B(r) = A(r) - Ps A(-r), from the pairs and singletons alone: D(r) - Ps D(-r), D(r) = P2(r) - a_r"""
    _, a, Ps, w = terms84(d, s)
    D = [0] + [sum(w(U) for U in PR[r]) - a[r] for r in range(1, 7)]
    B = [0] * 7
    for r in range(1, 7):
        B[r] = D[r] - Ps * D[(-r) % 7]
    A = A84(d, s)
    B[0] = A[0] - Ps * A[0]
    return B


def g_marks(d):
    marks = {r: 0 for r in range(1, 7)}
    for k in range(6):
        x, y = d[k], d[(k + 1) % 6]
        for m in ((-(x + y)) % 7, (x + y) % 7, (2 * x + y) % 7, (x + 2 * y) % 7):
            if m:
                marks[m] += 1
    return {r: -(-1) ** marks[r] for r in range(1, 7)}


def kappas(d):
    g = g_marks(d)
    return g[1] * g[2] * g[4], g[3] * g[6] * g[5]


def candidates(d):
    """Lemma 21.7: a_2 = kQ g(1) a_1, a_4 = kQ g(2) a_2, a_6 = kN g(3) a_3, a_5 = kN g(6) a_6"""
    g = g_marks(d)
    kQ, kN = kappas(d)
    out = []
    for a1, a3 in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
        a = {1: a1, 3: a3}
        a[2] = kQ * g[1] * a[1]; a[4] = kQ * g[2] * a[2]; a[6] = kN * g[3] * a[3]; a[5] = kN * g[6] * a[6]
        out.append(tuple(a[d[k]] for k in range(6)))
    return out


def pairing(d):
    pos = {d[k]: k for k in range(6)}
    t = []
    for q in Q7:
        dist = (pos[q] - pos[(-q) % 7]) % 6
        t.append({1: 'E', 2: 'D', 3: 'A', 4: 'D', 5: 'E'}[dist])
    return ''.join(sorted(t))


def iota(d):
    pos = {d[k]: k for k in range(6)}
    return [pos[(-d[k]) % 7] for k in range(6)]


def is_dihedral(perm):
    for r in range(6):
        for f in (False, True):
            if all(perm[k] == ((-k if f else k) + r) % 6 for k in range(6)):
                return True
    return False


def closes84(A):
    rational = len(set(A[1:])) == 1
    gauss = all(A[r] - A[0] == (A[1] - A[0]) * CHI[r] for r in range(1, 7)) and A[1] != A[3]
    return rational, gauss


def act(rot, refl, u, d, s):
    dd, ss = [None] * 6, [None] * 6
    for k in range(6):
        k2 = ((-k if refl else k) + rot) % 6
        dd[k2] = (u * d[k]) % 7
        ss[k2] = s[k]
    return tuple(dd), tuple(ss)


def level84(out):
    ok = True
    perms = list(itertools.permutations(range(1, 7)))
    # Lemma 21.9
    cnt = collections.Counter()
    for d in perms:
        kQ, kN = kappas(d)
        on_edges = pairing(d).count('E')
        ok &= kQ * kN == (-1) ** on_edges
        cnt[(pairing(d), 'rational' if kQ == kN else 'character')] += 1
    ok &= cnt == {('AAA', 'rational'): 48, ('AEE', 'rational'): 144, ('ADD', 'rational'): 144,
                  ('DDE', 'character'): 288, ('EEE', 'character'): 96}
    out.append("Lemma 21.9: kQ kN = (-1)^(value pairs on edges) on all 720 placements; types %s" % dict(cnt))
    # Lemma 21.10 and the sum rule on the candidates of every placement
    bad10 = 0; n10 = 0; bad11 = 0; nclose = 0; bad12 = 0; bad13 = 0; pass13 = collections.Counter()
    for d in perms:
        pt = pairing(d); kQ, kN = kappas(d); io = iota(d)
        cands = candidates(d)
        for s in cands:
            A = A84(d, s); Ps = prod(s); Nn = N84(s)
            ok &= Nn == sum(A)
            rat, gau = closes84(A)
            if rat or gau:
                nclose += 1
                if rat:
                    al = (Nn - A[0]) // 6
                    bad11 += not ((Nn - A[0]) % 6 == 0 and al % 2 == 0 and (al - 1 - kQ * Ps) % 4 == 0)
                else:
                    bad11 += Nn != 7 * A[0]
            if pt in ('AAA', 'AEE'):
                n10 += 1
                bad10 += not is_dihedral(io)
                si = tuple(s[io[k]] for k in range(6))
                ms = tuple(-x for x in s)
                Am = A84(d, ms)
                if Ps == 1:
                    bad10 += si != s or any(A[r] != A[(-r) % 7] for r in range(7))
                    # Lemma 21.13: p, q, r = signs of the value pairs; e(Q) = (-1)^edges inside Q
                    pos = {d[k]: k for k in range(6)}
                    eQ = (-1) ** E([pos[v] for v in Q7])
                    pqr = prod(s[pos[v]] for v in Q7)
                    if pt == 'AAA':
                        p, q, r = (s[pos[v]] for v in Q7)
                        ok &= Nn == 8 * p * q * r - 6 * (p + q + r) - 1 and A[0] == -1 + 2 * eQ * pqr
                        passes = eQ == 1 and kQ == 1
                    else:
                        axis = [v for v in Q7 if (pos[v] - pos[(-v) % 7]) % 6 == 3][0]
                        qq = s[pos[axis]]
                        p, r = (s[pos[v]] for v in Q7 if v != axis)
                        ok &= Nn == -4 * p * r - 6 * (p + r) + 2 * qq + 3 and A[0] == 3 + 2 * eQ * pqr
                        passes = (eQ == -1 and kQ == 1 and p == r and qq == 1) or \
                                 (eQ == 1 and kQ == -1 and p == -r and qq == -1)
                    # the closed-form conditions are exactly the sum rule with its residue mod 4
                    sr = (Nn - A[0]) % 12 == 0 and (((Nn - A[0]) // 6) - 1 - kQ) % 4 == 0
                    bad13 += passes != sr
                    pass13[(pt, passes, rat)] += 1
                else:
                    bad10 += si != ms or any(Am[r] != A[(-r) % 7] for r in range(7))
                    ok &= A[0] == (-3 if pt == 'AAA' else 1) and Nn == -3 - 2 * Es(s)
                    bad12 += rat or gau
    out.append("Lemma 21.10: iota dihedral and the candidate signs as stated on AAA and AEE, %d candidate pairs: failures %d"
               % (n10, bad10))
    out.append("Lemma 21.11: the %d closing candidate pairs all satisfy the sum rule with its residue mod 4: failures %d"
               % (nclose, bad11))
    out.append("Lemma 21.12: candidates with Ps = -1 on AAA and AEE that close: %d" % bad12)
    out.append("Lemma 21.13: closed forms hold; the stated conditions equal the sum rule: failures %d; "
               "(type, passes, closes) %s" % (bad13, dict(sorted(pass13.items()))))
    ok &= nclose == 168 and bad10 == 0 and bad11 == 0 and bad12 == 0 and bad13 == 0
    ok &= pass13 == {('AAA', True, True): 24, ('AAA', True, False): 72, ('AEE', False, False): 216,
                     ('AEE', True, True): 72}
    # orbit representatives, e(Q) and kappa
    reps = ['123456', '123564', '123645', '123654', '124356', '125643', '132546', '132645',
            '123465', '123546', '124365', '125346', '125463', '134526']
    line = []
    for name in reps:
        d = tuple(int(c) for c in name)
        pos = {d[k]: k for k in range(6)}
        kQ, kN = kappas(d)
        line.append("%s %s kQ%+d kN%+d e(Q)%+d" % (name, pairing(d), kQ, kN, (-1) ** E([pos[v] for v in Q7])))
    out.append("orbit representatives: " + '; '.join(line))
    # the certificate of Lemma 21.12 on 125643
    d = (1, 2, 5, 6, 4, 3)
    for s in candidates(d):
        if prod(s) == -1:
            _, a, Ps, w = terms84(d, s)
            P2 = [w(U) for U in PR[6]]
            out.append("  125643 %s: the pairs of sum 6, {1,5} and {2,4}, carry %s, so P(1) = %d (must be 0)"
                       % (sv(s), P2, sum(P2)))
            ok &= sum(P2) == 2
    # the remaining table
    out.append("The table that remains at 84 (ADD, the orbit of 123654, and the character rows kept by Lemma 21.3):")
    residual = 0; value_rows = 0
    for name in reps:
        d = tuple(int(c) for c in name)
        pt = pairing(d); kQ, kN = kappas(d)
        if pt in ('AEE',) or name == '132645':
            continue
        for s in candidates(d):
            Ps = prod(s)
            if pt in ('DDE', 'EEE'):
                m = {k for k in range(6) if s[k] < 0}
                if not (Ps == -1 and len(m) == 3 and any(m == {a, (a + 1) % 6, (a + 2) % 6} for a in range(6))):
                    continue
            if pt == 'AAA' and Ps == -1:
                continue
            residual += 1
            T = terms84(d, s)[0]
            A = [sum(T[r]) for r in range(7)]
            rat, gau = closes84(A)
            Nn = N84(s); B = B84(d, s)
            if rat or gau:
                out.append("  %s %s %s Ps%+d  closes: A(0..6) = %s" % (name, pt, sv(s), Ps, A))
                continue
            # certificate: the first two classes in the same square class with unequal A (both branches need equality
            # on the squares and on the non-squares), else 1 and 3 for the rational branch
            cert = None
            for C in (Q7, N7):
                for r1, r2 in itertools.combinations(C, 2):
                    if A[r1] != A[r2] and cert is None:
                        cert = (r1, r2)
            if cert is None:
                cert = (1, 3)
            r1, r2 = cert
            fmt = lambda r: ' '.join('+' if t > 0 else '-' for t in T[r])
            # does the row pass every lemma used (N.12 residues, the sum rule, the pair relation B)?
            if kQ == kN:
                al = (Nn - A[0]) / 6
                passes = al == int(al) and int(al) % 2 == 0 and (int(al) - 1 - kQ * Ps) % 4 == 0 and \
                    all(B[r] == (0 if Ps == 1 else 2 * int(al)) for r in range(1, 7))
            else:
                # a character-form shadow A(0) + mu chi(r) with the same residues mod 4 exists iff A(q) + A(n) = 2A(0)
                passes = Nn == 7 * A[0] and all(B[r] == 2 * A[0] for r in range(7)) and \
                    (A[1] + A[3] - 2 * A[0]) % 4 == 0 and len({A[r] % 4 for r in Q7}) == 1 and \
                    len({A[r] % 4 for r in N7}) == 1
            value_rows += passes
            out.append("  %s %s %s Ps%+d  A(%d) = %s = %+d,  A(%d) = %s = %+d%s"
                       % (name, pt, sv(s), Ps, r1, fmt(r1), A[r1], r2, fmt(r2), A[r2],
                          "   [passes the sum rule, its residues mod 4 and B: N = %d, A(0) = %d]" % (Nn, A[0])
                          if passes else ""))
    out.append("  rows %d; rows that pass every lemma and are decided by a value only: %d" % (residual, value_rows))
    ok &= residual == 14 and value_rows == 4
    return ok


# ------------------------------------------------------------------ level 60
def w60(J, s):
    return (-1) ** E([k for k in range(6) if J[k]]) * prod(s[k] for k in range(6) if J[k])


def terms60(bp, s):
    T = {r: [] for r in range(5)}
    for J in SUBSETS:
        h = sum(J) % 3
        if h == 1:
            continue
        r = (2 * sum((2 * J[k] - 1) * bp[k] for k in range(6))) % 5
        T[r].append(w60(J, s) * (1 if h == 0 else -1))
    return T


def A60(bp, s):
    T = terms60(bp, s)
    return [sum(T[r]) for r in range(5)], T


def level60(out):
    ok = True
    # type X, Ps = +1: z = place 1 (index 0), D = {2,6}, {3,4}, {3,5}
    out.append("Level 60, type X, Ps = +1: Lemma 60.9")
    z = 0
    real_rows = []
    for D in ((1, 5), (2, 3), (2, 4)):
        R = [k for k in range(6) if k != z and k not in D]
        bp = tuple(7 if k == z else (13 if k in D else 1) for k in range(6))
        x1, x2 = D
        EDR = sum(adj(x, y) for x in D for y in R)
        sRf = (-1) ** (int(adj(x1, x2)) + EDR)
        c = {x: (-1) ** (E(R) + sum(adj(x, y) for y in R)) for x in D}
        rows = 0; zeros = []
        for s in SIGNS:
            if prod(s) != 1 or prod(s[k] for k in R) != sRf:
                continue
            u1, u2 = c[x1] * s[x1], c[x2] * s[x2]
            if sum(s[k] for k in R) != sRf * (u1 * u2 - u1 - u2):      # A(2) = A(3), in the normal form of Lemma 60.6
                continue
            rows += 1
            A, T = A60(bp, s)
            ok &= A[2] == A[3]
            al = {x: sum((-1) ** adj(x, y) * s[y] for y in R) for x in D}
            R02 = sum((-1) ** adj(y1, y2) * s[y1] * s[y2] for y1, y2 in itertools.combinations(R, 2))
            nf = s[x1] * al[x1] + s[x2] * al[x2] + s[x1] * s[x2] * sRf - R02
            ok &= nf == A[1] - A[4]
            if nf == 0:
                zeros.append(s)
                real_rows.append((D, s, A, T))
        ok &= rows == 10
        out.append("  D = {%d,%d}: 10 rows; A(1) - A(4) = 0 on %d: %s" % (x1 + 1, x2 + 1, len(zeros),
                                                                       ' '.join(sv(s) for s in zeros)))
    ok &= len(real_rows) == 9
    K = (7, 6, 8, 12, 10)
    out.append("  the nine real rows: branch by L1 + L2 (Lemma N.12), N from the orbit table, A(0) and A(1)")
    nclose = 0
    for D, s, A, T in real_rows:
        L = [sum(t < 0 for t in T[r]) % 2 for r in range(5)]
        br = 'rational' if (L[1] + L[2]) % 2 == 1 else 'sqrt5'
        Nn = N60(s)
        ok &= Nn == sum(A) == A[0] + 2 * A[1] + 2 * A[2]
        if br == 'sqrt5':
            verdict = 'N = %d is not 0 mod 5: excluded by Lemma 60.7' % Nn
            ok &= Nn % 5 != 0
        else:
            cl = Nn - A[0] == 4 * A[1]
            nclose += cl
            verdict = 'N - A(0) = %d, 4 A(1) = %d: %s' % (Nn - A[0], 4 * A[1], 'closes, A = %d' % (A[0] - A[1])
                                                          if cl else 'does not close')
        fmt = lambda r: ' '.join('+' if t > 0 else '-' for t in T[r])
        out.append("    D = {%d,%d} %s %-2s %-8s A(0) = %s = %d; A(1) = %s = %d; %s"
                   % (D[0] + 1, D[1] + 1, sv(s), tail(s), br, fmt(0), A[0], fmt(1), A[1], verdict))
    ok &= nclose == 1
    # type Y
    out.append("Level 60, type Y: Lemma 60.10 (closed forms on the real rows)")
    total = collections.Counter()
    for name, P in (('cons', (0, 1, 2)), ('alt', (0, 2, 4)), ('pair', (0, 1, 3))):
        Qs = [k for k in range(6) if k not in P]
        bp = tuple(1 if k in P else 4 for k in range(6))
        eP = (-1) ** E(P)
        PQedges = [(a, b) for a in P for b in Qs if adj(a, b)]
        Qedges = [(a, b) for a, b in itertools.combinations(Qs, 2) if adj(a, b)]
        Pedges = [(a, b) for a, b in itertools.combinations(P, 2) if adj(a, b)]
        out.append("  %s: P = %s, e(P) = %+d, P-Q edges %s, edges in Q %s" % (
            name, [k + 1 for k in P], eP, [(a + 1, b + 1) for a, b in PQedges], [(a + 1, b + 1) for a, b in Qedges]))
        out.append("    s       tail   N  sigma  X  Y  s_P  A(0) A(2)  N=5A(0)  N=A(0)+4A(2)")
        for s in SIGNS:
            A, T = A60(bp, s)
            real = A[1] == A[4] and A[2] == A[3]
            sP, sQ = sum(s[k] for k in P), sum(s[k] for k in Qs)
            YP = sum(s[a] * s[b] for a, b in Pedges); YQ = sum(s[a] * s[b] for a, b in Qedges)
            ok &= real == (prod(s) == 1 and sP == sQ and YP == YQ)
            if not real:
                continue
            X = sum(s[a] * s[b] for a, b in PQedges)
            a0 = 2 - sP * sP + 2 * X
            a2 = eP * prod(s[k] for k in P) - (sP * sP - 3) // 2 + 2 * YQ
            Nn = N60(s)
            ok &= a0 == A[0] and a2 == A[2] and Nn == A[0] + 2 * A[1] + 2 * A[2]
            c5 = Nn == 5 * a0; cr = Nn == a0 + 4 * a2
            cl = A[1] == A[2] or A[1] + A[2] == 2 * A[0]
            ok &= cl == (c5 or cr)
            if c5 and not cr:
                ok &= (sv(min(dihedral(s), key=sv)) == '++-++-' and X == -2) or \
                      (sv(min(dihedral(s), key=sv)) == '++----' and X == 0)
            total[(name, cl)] += 1
            out.append("    %s  %-2s  %4d  %+d  %+d  %+d  %+d   %3d  %3d    %-5s    %-5s%s"
                       % (sv(s), tail(s), Nn, sP, X, YQ, prod(s[k] for k in P), a0, a2, c5, cr,
                          '   closes' if cl else ''))
    out.append("  rows by shape and closing: %s" % dict(total))
    ok &= total == {('cons', False): 10, ('cons', True): 2, ('alt', False): 17, ('alt', True): 3,
                    ('pair', False): 8, ('pair', True): 4}
    return ok


def main():
    out = []
    ok = True
    # the sum function
    bad = 0; orb = {}
    for s in SIGNS:
        e = esym(s); P = prod(s)
        bad += N84(s) != (N60(s) if P == 1 else -N60(s))
        bad += e[2] != (e[1] ** 2 - 6) // 2 - 2 * Es(s)
        bad += P == -1 and e[3] != 0
        rep = min(dihedral(s), key=sv)
        orb[sv(rep)] = (len(dihedral(s)), P, N60(s), N84(s), tail(s))
    out.append("The sum function: N84 = N60 for Ps = +1, -N60 for Ps = -1; e2 = (e1^2 - 6)/2 - 2E_s; e3 = 0 for Ps = -1:"
               " failures %d" % bad)
    out.append("  the thirteen dihedral orbits (representative, size, Ps, N at 60, N at 84, tail):")
    for k in sorted(orb):
        out.append("    %s %2d %+d %4d %4d %s" % ((k,) + orb[k]))
    ok &= bad == 0 and len(orb) == 13
    # N equals the sum of A at both levels, on every placement
    bad = 0
    for d in itertools.permutations(range(1, 7)):
        for s in SIGNS[::7]:
            bad += sum(A84(d, s)) != N84(s)
    for P in itertools.combinations(range(6), 3):
        bp = tuple(1 if k in P else 4 for k in range(6))
        for s in SIGNS:
            bad += sum(A60(bp, s)[0]) != N60(s)
    for zz in range(6):
        for D in itertools.combinations([k for k in range(6) if k != zz], 2):
            bp = tuple(7 if k == zz else (13 if k in D else 1) for k in range(6))
            for s in SIGNS:
                bad += sum(A60(bp, s)[0]) != N60(s)
    out.append("  N = sum of A on every placement at 60 (types X and Y) and on 720 x 10 pairs at 84: failures %d" % bad)
    ok &= bad == 0
    ok &= level84(out)
    ok &= level60(out)
    out.append("all checks passed" if ok else "SOME CHECK FAILED")
    print('\n'.join(out))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
