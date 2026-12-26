"""section_13_4_necessity_at_84_and_60_the_class_conditions_modulo_4_and_the_reality_conditions.py -- Lemma N.12 (the class conditions
modulo 4) applied to the 56-row table at 84 and to the 48 type-X rows with Ps = -1 at 60, and a normal form of the
reality conditions that shortens the second (24 December 2026). Lemma N.12 is cited, not reproved.

Builds on the paragraph "Necessity at 84 is read from one class function on Z/7" of subsection 13.4 (Lemmas 21.5 to 21.7,
the 56-row table) and the paragraph "Necessity at 60 is read from one class function on Z/5" of subsection 13.4 (Lemmas 60.4 to 60.7, the
type-X table), and on Lemma N.12 of the paragraph "Necessity at 28, 44, 52 and 68 is read from class sums at a
prime" (cited, not reproved).  Self-contained: the class functions are rebuilt here from their definitions.

Pinned, all exact:
  - level 84.  For every one of the 720 placements and 64 sign vectors and every class r != 0, the parity L_r of the
    number of terms -1 among the six terms of Lemma 21.5 satisfies (-1)^L_r = g(r) * Ps * a_r * a_2r, with g read from
    the edge marks of Lemma 21.8: Lemma N.12 at K = 6 is Lemma 21.7.  In both branches A is constant on the squares and
    on the non-squares, so N.12 forces L constant on each; that leaves the four candidates of Lemma 21.7 on every
    placement (2,880 in all), and on every placement their four tails are I, Ga, Gb and Gc: exactly one candidate per
    placement and tail.  All 168 closing pairs are candidates.  Class 0 gives no condition, because neither branch
    prescribes A(0).  Lemma 21.3 (modulo the prime above 7) keeps 4 of the 24 character-branch rows of the table and
    none is removed from the 32 rational-branch rows;
  - level 60, type X.  The class sizes are K = 7, 6, 8, 12, 10 on every placement.  N.12 on the class pairs (1, 4) and
    (2, 3) selects exactly the pairs (placement, s) that Lemma 60.6 selects, on all 60 placements and 64 sign vectors.
    On the 48 rows with Ps = -1 the remaining condition modulo 4 is the parity of L_1 + L_2, which selects the branch
    (1 for the rational branch, 0 for the branch Q sqrt5) and removes no row;
  - Lemma 60.8 (the normal form for Ps = -1), on the 48 rows: with u_x = c_x s_x on D, v_y = (-1)^deg_R(y) s_y on R,
    R_= and R_ne the places of R adjacent to both or neither, respectively to exactly one, place of D = {x1, x2},
    P_= and P_ne the sums of (-1)^[x1~y] v_y over them, Q_= and Q_ne the same sums of (-1)^[x1~y] s_y,
        A(2) - A(3) = -( 2 + 2 s_R ((u1+u2) P_= + (u1-u2) P_ne) + s_R (u1 u2 + u1 + u2) + sigma_R ) ,
        A(1) - A(4) = 2 s_R u1 u2 (sigma_= - sigma_ne) + c_x1 ((u1-u2) Q_= + (u1+u2) Q_ne) - s_R (-1)^E(R) sum v - s_R u1 u2 ;
    A(2) = A(3) holds on 2 + 5 + 6 = 13 of the 48 rows (D = {2,3}, {2,4}, {2,5}), found by four cases in u; A(1) = A(4)
    holds on 3 of these 13, the three real rows of the type-X table; one of them closes (D = {2,5}, s = -++--+, A = -1).
READING, open (may or may not be physics in terms of our current understanding): none; this is a statement about
cyclotomic sums.
"""
import sys, itertools, collections
sys.dont_write_bytecode = True

# ---------------------------------------------------------------- level 84
TR = {r: [V for V in itertools.combinations(range(1, 7), 3) if sum(V) % 7 == r] for r in range(7)}
PR = {r: [U for U in itertools.combinations(range(1, 7), 2) if sum(U) % 7 == r] for r in range(7)}
CHI = {1: 1, 2: 1, 4: 1, 3: -1, 5: -1, 6: -1}
HEX = {frozenset((k, (k + 1) % 6)) for k in range(6)}


def prod(v):
    p = 1
    for x in v:
        p *= x
    return p


def tail(s):
    o, e = sum(s[k] < 0 for k in (0, 2, 4)) % 2, sum(s[k] < 0 for k in (1, 3, 5)) % 2
    return {(0, 0): 'I', (1, 0): 'Ga', (0, 1): 'Gb', (1, 1): 'Gc'}[(o, e)]


def terms84(d, s):
    """the terms +-1 of A(r): six for r != 0 (Lemma 21.5), and for r = 0 the two constants and five terms"""
    edges = {frozenset((d[k], d[(k + 1) % 6])) for k in range(6)}
    pos = {d[k]: k for k in range(6)}
    a = {v: s[pos[v]] for v in range(1, 7)}
    Ps = prod(s)
    def w(X):
        return (-1) ** sum(1 for p in itertools.combinations(X, 2) if frozenset(p) in edges) * prod(a[v] for v in X)
    T = {0: [1, Ps, w((1, 2, 4)), w((3, 5, 6))] + [-Ps * w(U) for U in PR[0]]}
    for r in range(1, 7):
        T[r] = [w(V) for V in TR[r]] + [-a[r]] + [-Ps * w(U) for U in PR[(-r) % 7]]
    return T, a, Ps


def g_marks(d):
    marks = {r: 0 for r in range(1, 7)}
    for k in range(6):
        x, y = d[k], d[(k + 1) % 6]
        for m in ((-(x + y)) % 7, (x + y) % 7, (2 * x + y) % 7, (x + 2 * y) % 7):
            if m:
                marks[m] += 1
    return {r: -(-1) ** marks[r] for r in range(1, 7)}


def is_rational(A):
    return len(set(A[1:])) == 1


def is_gauss(A):
    return all(A[r] - A[0] == (A[1] - A[0]) * CHI[r] for r in range(1, 7)) and A[1] != A[3]


def act(rot, refl, u, d, s):
    dd, ss = [None] * 6, [None] * 6
    for k in range(6):
        k2 = ((-k if refl else k) + rot) % 6
        dd[k2] = (u * d[k]) % 7
        ss[k2] = s[k]
    return tuple(dd), tuple(ss)


def consecutive_three_minus(s):
    m = {k for k in range(6) if s[k] < 0}
    return len(m) == 3 and any(m == {a, (a + 1) % 6, (a + 2) % 6} for a in range(6))


def level84(out):
    perms = list(itertools.permutations(range(1, 7)))
    signs = list(itertools.product((1, -1), repeat=6))
    bad_id = bad_mod4 = 0
    ncand = 0; tails_ok = True; closing = set(); cand_set = set()
    for d in perms:
        g = g_marks(d)
        for s in signs:
            T, a, Ps = terms84(d, s)
            A = [sum(T[r]) for r in range(7)]
            for r in range(7):
                K, L = len(T[r]), sum(t < 0 for t in T[r]) % 2
                if (A[r] - (K - 2 * L)) % 4:
                    bad_mod4 += 1
                if r and (-1) ** L != g[r] * Ps * a[r] * a[(2 * r) % 7]:
                    bad_id += 1
            if is_rational(A) or is_gauss(A):
                closing.add((d, s))
        # N.12: L constant on {1,2,4} and on {3,6,5}
        cands = []
        for s in signs:
            T, a, Ps = terms84(d, s)
            L = {r: sum(t < 0 for t in T[r]) % 2 for r in range(1, 7)}
            if L[1] == L[2] == L[4] and L[3] == L[6] == L[5]:
                cands.append(s)
        ncand += len(cands)
        cand_set |= {(d, s) for s in cands}
        if len(cands) != 4 or sorted(tail(s) for s in cands) != ['Ga', 'Gb', 'Gc', 'I']:
            tails_ok = False
    out.append("Level 84")
    out.append("  N.12 congruence A(r) = K - 2L (mod 4), all classes, 720 x 64 pairs: failures %d" % bad_mod4)
    out.append("  (-1)^L_r = g(r) Ps a_r a_2r (Lemma 21.7's monomial with Lemma 21.8's marks), r != 0: failures %d" % bad_id)
    out.append("  candidates (L constant on the squares and on the non-squares): %d = 720 x 4; one per placement and"
               " tail on every placement: %s" % (ncand, tails_ok))
    out.append("  closing pairs: %d, all among the candidates: %s" % (len(closing), closing <= cand_set))
    # the 14 orbit representatives and the 56 rows
    seen, reps = set(), []
    for d in perms:
        if d in seen:
            continue
        orb = {act(rot, refl, u, d, (1,) * 6)[0] for rot in range(6) for refl in (False, True) for u in range(1, 7)}
        seen |= orb
        reps.append(min(orb))
    reps.sort()
    rows = collections.Counter(); kept = collections.Counter()
    for d in reps:
        g = g_marks(d)
        branch = 'rational' if g[1] * g[2] * g[4] == g[3] * g[6] * g[5] else 'character'
        for s in signs:
            T, a, Ps = terms84(d, s)
            L = {r: sum(t < 0 for t in T[r]) % 2 for r in range(1, 7)}
            if not (L[1] == L[2] == L[4] and L[3] == L[6] == L[5]):
                continue
            rows[branch] += 1
            if branch == 'rational' or (Ps == -1 and consecutive_three_minus(s)):
                kept[branch] += 1
    out.append("  orbit representatives %d; rows: rational %d, character %d; kept by Lemma 21.3: rational %d,"
               " character %d" % (len(reps), rows['rational'], rows['character'], kept['rational'], kept['character']))
    ok = (bad_mod4 == 0 and bad_id == 0 and ncand == 2880 and tails_ok and len(closing) == 168 and closing <= cand_set
          and len(reps) == 14 and rows == {'rational': 32, 'character': 24} and kept == {'rational': 32, 'character': 4})
    return ok


# ---------------------------------------------------------------- level 60, type X
SUBSETS = list(itertools.product((0, 1), repeat=6))


def adj(a, b):
    return frozenset((a, b)) in HEX


def E(X):
    return sum(1 for p in itertools.combinations(sorted(X), 2) if frozenset(p) in HEX)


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


def bp_X(z, D):
    return tuple(7 if k == z else (13 if k in D else 1) for k in range(6))


sv = lambda s: ''.join('+' if x > 0 else '-' for x in s)


def level60(out):
    out.append("Level 60, type X")
    signs = list(itertools.product((1, -1), repeat=6))
    placements = [(z, D) for z in range(6) for D in itertools.combinations([k for k in range(6) if k != z], 2)]
    Ks = set(); bad_mod4 = 0; mismatch = 0
    for z, D in placements:
        R = [k for k in range(6) if k != z and k not in D]
        bp = bp_X(z, D)
        Dadj = int(adj(*D)); ER = E(R); EDR = sum(adj(x, y) for x in D for y in R)
        for s in signs:
            T = terms60(bp, s)
            K = tuple(len(T[r]) for r in range(5)); Ks.add(K)
            L = [sum(t < 0 for t in T[r]) % 2 for r in range(5)]
            A = [sum(T[r]) for r in range(5)]
            bad_mod4 += sum((A[r] - (K[r] - 2 * L[r])) % 4 != 0 for r in range(5))
            n12 = (L[1] + L[4]) % 2 == ((K[1] - K[4]) // 2) % 2 and (L[2] + L[3]) % 2 == ((K[2] - K[3]) // 2) % 2
            Ps = prod(s); sR = prod(s[k] for k in R)
            l606 = sR == (-1) ** (Dadj + EDR) and Dadj % 2 == (ER + (1 - Ps) // 2) % 2
            mismatch += n12 != l606
    out.append("  class sizes K(0..4) on all 60 placements and 64 sign vectors: %s" % sorted(Ks))
    out.append("  N.12 congruence, all classes: failures %d" % bad_mod4)
    out.append("  N.12 on the pairs (1,4), (2,3) against Lemma 60.6's conditions, 60 x 64 pairs: disagreements %d"
               % mismatch)
    K = sorted(Ks)[0]
    ok = len(Ks) == 1 and K == (7, 6, 8, 12, 10) and bad_mod4 == 0 and mismatch == 0

    # the 48 rows: z = place 1, D = {2,3}, {2,4}, {2,5} (0-based {1,2}, {1,3}, {1,4}), Ps = -1, s_R forced
    z = 0
    branch_count = collections.Counter(); sol_a = []; real = []; bad_nf_a = bad_nf_b = 0
    for D in ((1, 2), (1, 3), (1, 4)):
        R = [k for k in range(6) if k != z and k not in D]
        bp = bp_X(z, D)
        x1, x2 = D
        ER = E(R); EDR = sum(adj(x, y) for x in D for y in R); Dadj = int(adj(x1, x2))
        sRf = (-1) ** (Dadj + EDR)
        c = {x: (-1) ** (ER + sum(adj(x, y) for y in R)) for x in D}
        Req = [y for y in R if adj(x1, y) == adj(x2, y)]
        Rne = [y for y in R if adj(x1, y) != adj(x2, y)]
        rows = 0
        for s in signs:
            if prod(s) != -1 or prod(s[k] for k in R) != sRf:
                continue
            rows += 1
            T = terms60(bp, s)
            A = [sum(T[r]) for r in range(5)]
            L = [sum(t < 0 for t in T[r]) % 2 for r in range(5)]
            branch_count['rational' if (L[1] + L[2]) % 2 == ((K[1] - K[2]) // 2) % 2 else 'sqrt5'] += 1
            assert ((K[1] - K[2]) // 2) % 2 == 1 and ((K[1] + K[2] - 2 * K[0]) // 2) % 2 == 0
            u1, u2 = c[x1] * s[x1], c[x2] * s[x2]
            v = {y: (-1) ** sum(adj(y, y2) for y2 in R if y2 != y) * s[y] for y in R}
            Peq = sum((-1) ** adj(x1, y) * v[y] for y in Req); Pne = sum((-1) ** adj(x1, y) * v[y] for y in Rne)
            Qeq = sum((-1) ** adj(x1, y) * s[y] for y in Req); Qne = sum((-1) ** adj(x1, y) * s[y] for y in Rne)
            seq = sum(s[y] for y in Req); sne = sum(s[y] for y in Rne); sig = seq + sne
            sR = sRf
            fa = -(2 + 2 * sR * ((u1 + u2) * Peq + (u1 - u2) * Pne) + sR * (u1 * u2 + u1 + u2) + sig)
            fb = (2 * sR * u1 * u2 * (seq - sne) + c[x1] * ((u1 - u2) * Qeq + (u1 + u2) * Qne)
                  - sR * (-1) ** ER * sum(v.values()) - sR * u1 * u2)
            bad_nf_a += fa != A[2] - A[3]
            bad_nf_b += fb != A[1] - A[4]
            if fa == 0:
                sol_a.append((D, s, fb))
                if fb == 0:
                    real.append((D, s, A))
        assert rows == 16
    out.append("  the 48 rows: branch fixed by L_1 + L_2 (mod 4 conditions): %s; no row removed" % dict(branch_count))
    out.append("  Lemma 60.8 normal form: A(2) - A(3) failures %d, A(1) - A(4) failures %d (on 48 rows)"
               % (bad_nf_a, bad_nf_b))
    per = collections.Counter(tuple(k + 1 for k in D) for D, s, fb in sol_a)
    out.append("  A(2) = A(3) on %d rows, by placement %s" % (len(sol_a), dict(per)))
    for D, s, fb in sol_a:
        out.append("    D = {%d,%d}  %s  %-2s  A(1) - A(4) = %d" % (D[0] + 1, D[1] + 1, sv(s), tail(s), fb))
    out.append("  real rows (both differences zero): %d" % len(real))
    closes = []
    for D, s, A in real:
        rat = A[1] == A[2] == A[3] == A[4]
        sq5 = A[1] == A[4] and A[2] == A[3] and A[1] + A[2] == 2 * A[0] and A[1] != A[2]
        if rat or sq5:
            closes.append((D, s))
        out.append("    D = {%d,%d}  %s  %-2s  A(0..4) = %s  %s" % (D[0] + 1, D[1] + 1, sv(s), tail(s),
                   ' '.join(str(x) for x in A), 'closes' if rat or sq5 else 'does not close'))
    ok = ok and bad_nf_a == 0 and bad_nf_b == 0 and len(sol_a) == 13 and dict(per) == {(2, 3): 2, (2, 4): 5, (2, 5): 6}
    ok = ok and len(real) == 3 and closes == [((1, 4), (-1, 1, 1, -1, -1, 1))]
    # the family formulas of Lemma 60.8, evaluated row by row (1-based labels, s[k-1] = s_k)
    fam = {((1, 2), '-+++++'): 4, ((1, 2), '+-++--'): -8}
    for D, s, fb in sol_a:
        S = {k: s[k - 1] for k in range(1, 7)}
        if D == (1, 3):
            if S[2] == 1 and S[4] == -1:              # u = (+,+): 5 s5 + 2 s6 + 1
                pred = 5 * S[5] + 2 * S[6] + 1
            else:                                     # u = (u1, -u1), u1 = -s5
                pred = S[3] + 3 * S[6] - S[5] + 2 * S[5] * (S[3] - S[6]) - 1
        elif D == (1, 4):
            if S[2] == 1 and S[5] == -1:              # u = (+,+): 3 - s3 + 3 s4 + s6
                pred = 3 - S[3] + 3 * S[4] + S[6]
            elif S[2] == -1 and S[5] == 1:            # u = (-,-), R all minus
                pred = -4
            else:                                     # u = (-,+): s3 + s4 - s6 - 3
                pred = S[3] + S[4] - S[6] - 3
        else:
            pred = fam[(D, sv(s))]
        ok = ok and pred == fb
    out.append("  the family formulas of Lemma 60.8 for A(1) - A(4) agree on the 13 rows: %s" % ok)
    return ok


def main():
    out = []
    ok84 = level84(out)
    ok60 = level60(out)
    out.append("all checks passed" if ok84 and ok60 else "SOME CHECK FAILED")
    print('\n'.join(out))
    return 0 if ok84 and ok60 else 1


if __name__ == '__main__':
    sys.exit(main())
